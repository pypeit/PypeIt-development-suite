#!/usr/bin/env python3
"""
s3_set_acl.py: set the pypeit bucket's ACL, and add or remove bucket users.

What it does
    Reads the live bucket ACL, builds the new ACL from it, and prints both side by
    side.  Without --execute it stops there and changes nothing.  With --execute it
    saves the new ACL to the backup directory, applies it with
    ``put-bucket-acl --access-control-policy file://...``, reads the ACL back, and
    checks that it matches.

    The new ACL keeps the Owner as it is and copies every existing grantee's id,
    display name, and type from the live ACL (nothing is retyped).  --add adds a
    user by Nautilus S3 user id; --remove removes one.  Permissions follow one
    rule: users in FULL_CONTROL_IDS get one FULL_CONTROL grant; every other grantee
    gets two grants, READ (list the bucket) and WRITE (create, overwrite, and delete
    objects).  Reading objects is not part of either; the bucket policy lets anyone
    read objects.  With no --add or --remove, the script only re-applies that rule
    to the live grantees (and says "Nothing to do" if they already follow it).

    It stops if the ACL has a grantee that is not a CanonicalUser; if --add names a
    user who is already a grantee, or --remove one who is not; if the result would
    not give the bucket owner FULL_CONTROL; or (with --execute) if the backup
    directory holds no backup of the live ACL.  Make that backup first with
    s3_backup_access.sh.

    A Nautilus S3 user id is not always the Matrix or CILogon name; e.g. one user's
    id is a base64 CILogon string.  Ask the user for the id their S3 credentials
    belong to.  Ceph is expected to reject an id it does not know; the read-back
    after --execute shows whether the grant took.

Undo
    Put back the ACL saved by s3_backup_access.sh:
        aws --endpoint-url https://s3-west.nrp-nautilus.io s3api put-bucket-acl \\
            --bucket pypeit --access-control-policy \\
            file://$HOME/pypeit_s3_backup/pypeit_acl_<stamp>.json
    The script prints this command with the actual file name.  The bucket owner
    keeps control of the bucket whatever the ACL says, so a bad ACL can always be
    repaired this way.

Usage
    nautilus/scripts/s3_set_acl.py [--add ID [--name NAME]] [--remove ID]
                                   [--execute] [--backup-dir DIR]
    --add and --remove may each be given more than once.  DIR defaults to
    $HOME/pypeit_s3_backup.

Credentials: the caller's default aws profile (the bucket owner's).
"""

import argparse
import datetime
import json
import subprocess
import sys
from pathlib import Path

ENDPOINT = 'https://s3-west.nrp-nautilus.io'
BUCKET = 'pypeit'

# Users who have FULL_CONTROL (Q&A F2, 2026-12-19).  Everyone else gets READ + WRITE.
FULL_CONTROL_IDS = ['profx', 'westfall']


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
    Stop unless every grantee of the live ACL is a canonical user.

    Parameters
    ----------
    acl : dict
        The live ACL.
    """
    problems = [
        f'grantee of type {g.get("Type")}: {g.get("URI", g.get("ID"))}'
        for g in grantees(acl) if g.get('Type') != 'CanonicalUser'
    ]
    if len(problems) > 0:
        print('STOPPING: the live ACL has grants this script does not handle:',
              file=sys.stderr)
        for p in problems:
            print('  ' + p, file=sys.stderr)
        sys.exit(1)


def build_new_acl(acl, add=None, names=None, remove=None):
    """
    Build the new ACL from the live one.

    Parameters
    ----------
    acl : dict
        The live ACL.
    add : list of str, optional
        Nautilus S3 user ids to add as grantees.
    names : list of str, optional
        Display names for the users in ``add``, in the same order.  Used only for
        printing; Ceph fills in the real display name.
    remove : list of str, optional
        User ids to remove.

    Returns
    -------
    dict
        The new ACL: the same ``Owner``; ``FULL_CONTROL`` for the users in
        ``FULL_CONTROL_IDS``; ``READ`` and ``WRITE`` for every other grantee.
    """
    add = [] if add is None else add
    names = [] if names is None else names
    remove = [] if remove is None else remove

    live_ids = [g['ID'] for g in grantees(acl)]
    problems = []
    for i in add:
        if i in live_ids:
            problems.append(f'--add {i}: already a grantee')
    for i in remove:
        if i not in live_ids:
            problems.append(f'--remove {i}: not a grantee')
    for i in set(add) & set(remove):
        problems.append(f'{i} is given to both --add and --remove')
    if acl['Owner'].get('ID') in remove:
        problems.append(f'--remove {acl["Owner"].get("ID")}: that is the bucket owner')
    if len(problems) > 0:
        sys.exit('STOPPING:\n  ' + '\n  '.join(problems))

    users = [dict(g) for g in grantees(acl) if g['ID'] not in remove]
    for k, i in enumerate(add):
        g = {'ID': i, 'Type': 'CanonicalUser'}
        if k < len(names):
            g['DisplayName'] = names[k]
        users.append(g)

    grants = []
    for g in users:
        perms = ['FULL_CONTROL'] if g['ID'] in FULL_CONTROL_IDS else ['READ', 'WRITE']
        for p in perms:
            grants.append({'Grantee': dict(g), 'Permission': p})
    new = {'Owner': dict(acl['Owner']), 'Grants': grants}

    owner = acl['Owner'].get('ID')
    if (owner, 'FULL_CONTROL') not in grant_set(new)[1]:
        sys.exit(f'STOPPING: the new ACL would not give the owner ({owner}) FULL_CONTROL; '
                 'add the owner to FULL_CONTROL_IDS.')
    return new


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
        p = '+'.join(g['Permission'] for g in acl['Grants'] if g['Grantee'].get('ID') == gid)
        return '-' if len(p) == 0 else p

    print(f'Owner: {old["Owner"].get("ID")} ({old["Owner"].get("DisplayName")})'
          f'  ->  {new["Owner"].get("ID")}')
    print(f'  {"grantee":<20} {"id":<24} {"live":<14} {"new":<14}')
    everyone = grantees(old) + [g for g in grantees(new)
                                if g['ID'] not in [h['ID'] for h in grantees(old)]]
    for g in everyone:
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
        description='Set the pypeit bucket ACL: FULL_CONTROL for '
                    f'{", ".join(FULL_CONTROL_IDS)}, READ + WRITE for every other grantee.  '
                    'Optionally add or remove grantees.  Prints the plan; changes nothing '
                    'without --execute.'
    )
    parser.add_argument('--add', action='append', default=[], metavar='ID',
                        help='Nautilus S3 user id to add (READ + WRITE unless listed in '
                             'FULL_CONTROL_IDS).  May be repeated.')
    parser.add_argument('--name', action='append', default=[], metavar='NAME',
                        help='Display name for the matching --add, for the printout only.')
    parser.add_argument('--remove', action='append', default=[], metavar='ID',
                        help='User id to remove from the ACL.  May be repeated.')
    parser.add_argument('--execute', default=False, action='store_true',
                        help='Apply the new ACL.  Without it, only print the plan.')
    parser.add_argument('--backup-dir', type=Path, default=Path.home() / 'pypeit_s3_backup',
                        help='Directory holding the s3_backup_access.sh backups.')
    args = parser.parse_args()

    live = get_live_acl()
    check_live(live)
    new = build_new_acl(live, add=args.add, names=args.name, remove=args.remove)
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
