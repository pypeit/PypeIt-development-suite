#!/usr/bin/env python3
"""
s3_set_acl.py: replace the pypeit bucket's ACL so that only the users in
FULL_CONTROL_IDS keep full control, and every other grantee gets READ + WRITE.

What it does
    Reads the live bucket ACL, builds the new ACL from it, and prints both side by
    side.  Without --execute it stops there and changes nothing.  With --execute it
    saves the new ACL to the backup directory, applies it with
    ``put-bucket-acl --access-control-policy file://...``, reads the ACL back, and
    checks that it matches.

    The new ACL keeps the Owner as it is, and copies every grantee's id, display
    name, and type from the live ACL (nothing is retyped).  Nobody is added or
    removed.  Users in FULL_CONTROL_IDS get one FULL_CONTROL grant; every other
    grantee gets two grants, READ (list the bucket) and WRITE (create, overwrite,
    and delete objects).  Reading objects is not part of either; the bucket policy
    lets anyone read objects.

    It stops if the live grantees are not exactly EXPECTED_IDS, if the ACL has a
    grantee that is not a CanonicalUser, or (with --execute) if the backup directory
    holds no backup of the live ACL, made by s3_backup_access.sh.

Undo
    Put back the ACL saved by s3_backup_access.sh:
        aws --endpoint-url https://s3-west.nrp-nautilus.io s3api put-bucket-acl \\
            --bucket pypeit --access-control-policy \\
            file://$HOME/pypeit_s3_backup/pypeit_acl_<stamp>.json
    The script prints this command with the actual file name.  The bucket owner
    keeps control of the bucket whatever the ACL says, so a bad ACL can always be
    repaired this way.

Usage
    nautilus/scripts/s3_set_acl.py [--execute] [--backup-dir DIR]
    DIR defaults to $HOME/pypeit_s3_backup.

Credentials: the caller's default aws profile (the bucket owner's).
"""

import argparse
import datetime
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ENDPOINT = 'https://s3-west.nrp-nautilus.io'
BUCKET = 'pypeit'

# Users who keep FULL_CONTROL (Q&A F2, 2026-12-19).
FULL_CONTROL_IDS = ['profx', 'westfall']

# The grantees the live ACL must have, exactly, for the script to go on (2026-12-19).
# The long id is a CILogon user (display name Debora Pelliccia).
EXPECTED_IDS = [
    'profx', 'westfall', 'bradpholden', 'tbowerslowelledu',
    'aHR0cDovL2NpbG9nb24ub3JnL3NlcnZlckEvdXNlcnMvNTE1MTAyMzE='
]


def run(cmd):
    """
    Print a command, run it, and return its standard output.

    Parameters
    ----------
    cmd : list of str
        The command and its arguments.

    Returns
    -------
    str
        The command's standard output.  The script exits if the command fails.
    """
    print('+ ' + ' '.join(cmd), file=sys.stderr)
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        sys.stderr.write(result.stderr)
        sys.exit(f'ERROR: command failed with exit code {result.returncode}')
    return result.stdout


def get_live_acl():
    """
    Read the live bucket ACL.

    Returns
    -------
    dict
        The ACL as returned by ``get-bucket-acl --output json``.
    """
    return json.loads(run([
        'aws', '--endpoint-url', ENDPOINT, 's3api', 'get-bucket-acl', '--bucket', BUCKET,
        '--output', 'json'
    ]))


def grant_set(acl):
    """
    Reduce an ACL to a comparable form.

    Parameters
    ----------
    acl : dict
        An ACL with ``Owner`` and ``Grants``.

    Returns
    -------
    tuple
        The owner's id and the sorted (grantee id, permission) pairs.
    """
    pairs = sorted((g['Grantee'].get('ID', g['Grantee'].get('URI')), g['Permission'])
                   for g in acl['Grants'])
    return acl['Owner'].get('ID'), pairs


def grantees(acl):
    """
    List an ACL's grantees in order of first appearance, without repeats.

    Parameters
    ----------
    acl : dict
        An ACL with ``Grants``.

    Returns
    -------
    list of dict
        One ``Grantee`` dictionary per distinct grantee.
    """
    seen = []
    result = []
    for g in acl['Grants']:
        key = g['Grantee'].get('ID', g['Grantee'].get('URI'))
        if key not in seen:
            seen.append(key)
            result.append(g['Grantee'])
    return result


def check_live(acl):
    """
    Stop unless the live ACL has exactly the expected grantees, all canonical users.

    Parameters
    ----------
    acl : dict
        The live ACL.
    """
    problems = []
    for g in grantees(acl):
        if g.get('Type') != 'CanonicalUser':
            problems.append(f'grantee of type {g.get("Type")}: {g.get("URI", g.get("ID"))}')
    live_ids = {g.get('ID') for g in grantees(acl) if g.get('Type') == 'CanonicalUser'}
    for i in sorted(live_ids - set(EXPECTED_IDS)):
        problems.append(f'unexpected grantee in the live ACL: {i}')
    for i in sorted(set(EXPECTED_IDS) - live_ids):
        problems.append(f'expected grantee missing from the live ACL: {i}')
    for i in FULL_CONTROL_IDS:
        if i not in EXPECTED_IDS:
            problems.append(f'FULL_CONTROL user {i} is not in EXPECTED_IDS')
    if len(problems) > 0:
        print('STOPPING: the live ACL is not what this script expects:', file=sys.stderr)
        for p in problems:
            print('  ' + p, file=sys.stderr)
        print('Update EXPECTED_IDS only if the difference is understood.', file=sys.stderr)
        sys.exit(1)


def build_new_acl(acl):
    """
    Build the new ACL from the live one.

    Parameters
    ----------
    acl : dict
        The live ACL.

    Returns
    -------
    dict
        The new ACL: the same ``Owner``; ``FULL_CONTROL`` for the users in
        ``FULL_CONTROL_IDS``; ``READ`` and ``WRITE`` for every other grantee.
    """
    grants = []
    for g in grantees(acl):
        perms = ['FULL_CONTROL'] if g['ID'] in FULL_CONTROL_IDS else ['READ', 'WRITE']
        for p in perms:
            grants.append({'Grantee': dict(g), 'Permission': p})
    return {'Owner': dict(acl['Owner']), 'Grants': grants}


def show(old, new):
    """
    Print the live and new permissions of each grantee side by side.

    Parameters
    ----------
    old : dict
        The live ACL.
    new : dict
        The new ACL.
    """
    def perms(acl, gid):
        return '+'.join(g['Permission'] for g in acl['Grants'] if g['Grantee'].get('ID') == gid)

    print(f'Owner: {old["Owner"].get("ID")} ({old["Owner"].get("DisplayName")})'
          f'  ->  {new["Owner"].get("ID")}')
    print(f'  {"grantee":<20} {"id":<24} {"live":<14} {"new":<14}')
    for g in grantees(old):
        gid = g['ID']
        short = gid if len(gid) <= 24 else gid[:21] + '...'
        print(f'  {str(g.get("DisplayName")):<20} {short:<24} {perms(old, gid):<14} '
              f'{perms(new, gid):<14}')


def find_backup(backup_dir, live):
    """
    Find the newest backup file whose ACL is the live ACL.

    Parameters
    ----------
    backup_dir : :class:`pathlib.Path`
        The directory written by ``s3_backup_access.sh``.
    live : dict
        The live ACL.

    Returns
    -------
    :class:`pathlib.Path` or None
        The backup file, or None if there is none.
    """
    if not backup_dir.is_dir():
        return None
    for f in sorted(backup_dir.glob('pypeit_acl_2*.json'), reverse=True):
        try:
            if grant_set(json.loads(f.read_text())) == grant_set(live):
                return f
        except (ValueError, KeyError):
            continue
    return None


def main():
    """
    Run the script; see the module docstring.
    """
    parser = argparse.ArgumentParser(
        description='Replace the pypeit bucket ACL: FULL_CONTROL for '
                    f'{", ".join(FULL_CONTROL_IDS)}, READ + WRITE for everyone else.'
    )
    parser.add_argument('--execute', default=False, action='store_true',
                        help='Apply the new ACL.  Without it, only print the plan.')
    parser.add_argument('--backup-dir', type=Path, default=Path.home() / 'pypeit_s3_backup',
                        help='Directory holding the s3_backup_access.sh backups.')
    args = parser.parse_args()

    live = get_live_acl()
    check_live(live)
    new = build_new_acl(live)
    print()
    show(live, new)
    print()

    if grant_set(live) == grant_set(new):
        print('The live ACL already matches the new ACL.  Nothing to do.')
        return 0

    backup = find_backup(args.backup_dir, live)
    if backup is None:
        print(f'No backup of the live ACL found in {args.backup_dir}.  '
              'Run nautilus/scripts/s3_backup_access.sh first.')
        if args.execute:
            sys.exit('REFUSING to change the ACL without a backup.')
    else:
        print(f'Backup of the live ACL: {backup}')
        print(f'Undo: aws --endpoint-url {ENDPOINT} s3api put-bucket-acl --bucket {BUCKET} '
              f'--access-control-policy file://{backup}')
    print()

    if not args.execute:
        print('New ACL JSON:')
        print(json.dumps(new, indent=4))
        print()
        print('Dry run: nothing was changed.  Re-run with --execute to apply.')
        return 0

    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    new_file = args.backup_dir / f'pypeit_acl_new_{stamp}.json'
    new_file.write_text(json.dumps(new, indent=4) + '\n')
    print(f'Saved the new ACL to {new_file}')

    run([
        'aws', '--endpoint-url', ENDPOINT, 's3api', 'put-bucket-acl', '--bucket', BUCKET,
        '--access-control-policy', f'file://{new_file}'
    ])

    print()
    print('Reading the ACL back:')
    after = get_live_acl()
    show(live, after)
    print()
    if grant_set(after) != grant_set(new):
        print('ERROR: the live ACL does not match the new ACL.  Check it by hand; to undo, '
              'use the command above.', file=sys.stderr)
        return 1
    print('OK: the live ACL now matches the new ACL.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
