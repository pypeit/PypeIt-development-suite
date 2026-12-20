#!/usr/bin/env bash
#
# s3_apply_policy.sh: replace the pypeit bucket's policy with the read-only policy in
# nautilus/s3_pypeit_policy.json.
#
# What it does
#   Without --execute (the default): checks the policy file, then shows the live
#   policy and the policy that would replace it.  Changes nothing.
#   With --execute: also runs put-bucket-policy with the file, reads the policy back,
#   and checks that the live policy now matches the file.
#
#   It refuses to go on if the file grants anything other than s3:GetObject, or has
#   any statement that is not "Effect": "Allow".  With --execute it also refuses
#   unless a backup of the live policy exists in the backup directory (made by
#   s3_backup_access.sh), so there is always a way back.
#
# Undo
#   Put back the policy saved by s3_backup_access.sh:
#     aws --endpoint-url https://s3-west.nrp-nautilus.io s3api put-bucket-policy \
#         --bucket pypeit --policy file://$HOME/pypeit_s3_backup/pypeit_policy_<stamp>.json
#   The script prints this command with the actual file name.  Note that the old
#   policy lets anyone upload and delete objects; undo only to recover from a broken
#   job, and only for as long as needed.
#
# Usage
#   nautilus/scripts/s3_apply_policy.sh [--execute] [--backup-dir DIR]
#   DIR defaults to $HOME/pypeit_s3_backup.
#
# Credentials: the caller's default aws profile (the bucket owner's).

set -euo pipefail

ENDPOINT=https://s3-west.nrp-nautilus.io
BUCKET=pypeit
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
POLICY_FILE=$(cd "$SCRIPT_DIR/.." && pwd)/s3_pypeit_policy.json
BACKUP_DIR=$HOME/pypeit_s3_backup
EXECUTE=0

while [ $# -gt 0 ]; do
    case $1 in
        --execute) EXECUTE=1 ;;
        --backup-dir) BACKUP_DIR=$2; shift ;;
        -h|--help) sed -n '2,32p' "$0"; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; exit 2 ;;
    esac
    shift
done

# Print a command, then run it.
run() {
    echo "+ $*" >&2
    "$@"
}

# Policy checks and comparisons, done in Python for reliable JSON handling.
#   check FILE          exit 1 unless every statement is Allow with only s3:GetObject
#   same FILE1 FILE2    exit 0 if the two policies are the same JSON, 1 otherwise
#   show FILE           print one line per statement
policy_tool() {
    python3 - "$@" <<'EOF'
import json, sys

def load(path):
    with open(path) as f:
        return json.load(f)

def actions(stmt):
    a = stmt.get('Action', [])
    return [a] if isinstance(a, str) else list(a)

def normalize(doc):
    stmts = []
    for s in doc['Statement']:
        s = dict(s)
        s['Action'] = sorted(actions(s))
        if isinstance(s.get('Resource'), list):
            s['Resource'] = sorted(s['Resource'])
        stmts.append(json.dumps(s, sort_keys=True))
    return sorted(stmts)

cmd = sys.argv[1]
if cmd == 'check':
    doc = load(sys.argv[2])
    bad = []
    if len(doc.get('Statement', [])) == 0:
        bad.append('no statements')
    for i, s in enumerate(doc.get('Statement', [])):
        if s.get('Effect') != 'Allow':
            bad.append(f'statement {i}: Effect is {s.get("Effect")!r}, not "Allow"')
        extra = [a for a in actions(s) if a != 's3:GetObject']
        if len(extra) > 0:
            bad.append(f'statement {i}: grants {extra}')
        if 'NotAction' in s or 'NotResource' in s or 'NotPrincipal' in s:
            bad.append(f'statement {i}: uses a Not* element')
    if len(bad) > 0:
        print('REFUSING: the policy file grants more than s3:GetObject:', file=sys.stderr)
        for b in bad:
            print('  ' + b, file=sys.stderr)
        sys.exit(1)
elif cmd == 'same':
    sys.exit(0 if normalize(load(sys.argv[2])) == normalize(load(sys.argv[3])) else 1)
elif cmd == 'show':
    for s in load(sys.argv[2])['Statement']:
        print(f'  {s.get("Effect")}  Principal={s.get("Principal")}  '
              f'Action={actions(s)}  Resource={s.get("Resource")}')
EOF
}

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
LIVE=$TMP/live_policy.json

echo "== Policy file: $POLICY_FILE"
run python3 -m json.tool "$POLICY_FILE" > /dev/null
policy_tool check "$POLICY_FILE"
policy_tool show "$POLICY_FILE"
echo

echo "== Live policy on s3://$BUCKET"
run aws --endpoint-url "$ENDPOINT" s3api get-bucket-policy --bucket "$BUCKET" \
    --query Policy --output text > "$LIVE"
policy_tool show "$LIVE"
echo

if policy_tool same "$LIVE" "$POLICY_FILE"; then
    echo "The live policy already matches the file.  Nothing to do."
    exit 0
fi

# Find the newest backup whose content is the live policy.
BACKUP=""
if [ -d "$BACKUP_DIR" ]; then
    while IFS= read -r f; do
        if policy_tool same "$f" "$LIVE"; then
            BACKUP=$f
            break
        fi
    done < <(ls -1r "$BACKUP_DIR"/pypeit_policy_*.json 2>/dev/null || true)
fi

if [ -z "$BACKUP" ]; then
    echo "No backup of the live policy found in $BACKUP_DIR."
    echo "Run nautilus/scripts/s3_backup_access.sh first."
    if [ $EXECUTE -eq 1 ]; then
        echo "REFUSING to change the policy without a backup." >&2
        exit 1
    fi
else
    echo "Backup of the live policy: $BACKUP"
fi
echo

echo "== Plan"
echo "  aws --endpoint-url $ENDPOINT s3api put-bucket-policy --bucket $BUCKET --policy file://$POLICY_FILE"
echo "  then read the policy back and check that it matches the file."
if [ -n "$BACKUP" ]; then
    echo "  Undo: aws --endpoint-url $ENDPOINT s3api put-bucket-policy --bucket $BUCKET --policy file://$BACKUP"
fi
echo

if [ $EXECUTE -eq 0 ]; then
    echo "Dry run: nothing was changed.  Re-run with --execute to apply."
    exit 0
fi

echo "== Applying"
run aws --endpoint-url "$ENDPOINT" s3api put-bucket-policy --bucket "$BUCKET" \
    --policy "file://$POLICY_FILE"

echo
echo "== Reading the policy back"
run aws --endpoint-url "$ENDPOINT" s3api get-bucket-policy --bucket "$BUCKET" \
    --query Policy --output text > "$LIVE"
policy_tool show "$LIVE"
if policy_tool same "$LIVE" "$POLICY_FILE"; then
    echo
    echo "OK: the live policy now matches $POLICY_FILE."
else
    echo
    echo "ERROR: the live policy does not match the file.  Check it by hand." >&2
    exit 1
fi
