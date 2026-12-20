#!/usr/bin/env bash
#
# s3_backup_access.sh: save the pypeit bucket's policy and ACL to local files.
#
# What it does
#   Reads the bucket policy and the bucket ACL of the pypeit bucket on Nautilus S3
#   and writes each to a timestamped JSON file:
#       <dir>/pypeit_policy_<UTC timestamp>.json   the policy document
#       <dir>/pypeit_acl_<UTC timestamp>.json      exactly what get-bucket-acl returns
#   <dir> is the first argument, default $HOME/pypeit_s3_backup.  Keep it outside
#   the repository: the ACL holds user ids.
#
#   The policy file holds the policy document itself (the "Policy" string that
#   get-bucket-policy returns), so it can be passed straight back to
#   put-bucket-policy.  The ACL file is the unmodified JSON from get-bucket-acl,
#   which put-bucket-acl --access-control-policy accepts.
#
# Read-only: it changes nothing on the bucket, so it has no --execute option.
# Undo: nothing to undo; delete the files if they are not wanted.
#
# Usage
#   nautilus/scripts/s3_backup_access.sh [backup_dir]
#
# Credentials: the caller's default aws profile (the bucket owner's, to read the
# policy and ACL).  Nothing secret is written.

set -euo pipefail

ENDPOINT=https://s3-west.nrp-nautilus.io
BUCKET=pypeit
DIR=${1:-$HOME/pypeit_s3_backup}
STAMP=$(date -u +%Y%m%dT%H%M%SZ)
POLICY_FILE=$DIR/${BUCKET}_policy_$STAMP.json
ACL_FILE=$DIR/${BUCKET}_acl_$STAMP.json

# Print a command, then run it.
run() {
    echo "+ $*" >&2
    "$@"
}

run mkdir -p "$DIR"
run chmod 700 "$DIR"

# Write to a temporary name first so that a failed call leaves no partial file.
run aws --endpoint-url "$ENDPOINT" s3api get-bucket-policy --bucket "$BUCKET" \
    --query Policy --output text > "$POLICY_FILE.tmp"
run python3 -m json.tool "$POLICY_FILE.tmp" > /dev/null
mv "$POLICY_FILE.tmp" "$POLICY_FILE"

run aws --endpoint-url "$ENDPOINT" s3api get-bucket-acl --bucket "$BUCKET" \
    --output json > "$ACL_FILE.tmp"
run python3 -m json.tool "$ACL_FILE.tmp" > /dev/null
mv "$ACL_FILE.tmp" "$ACL_FILE"

echo
echo "Wrote:"
echo "  $POLICY_FILE"
echo "  $ACL_FILE"
echo
echo "Policy actions saved:"
python3 -c 'import json,sys; [print("  ", s.get("Effect"), s.get("Principal"), s.get("Action"), s.get("Resource")) for s in json.load(open(sys.argv[1]))["Statement"]]' "$POLICY_FILE"
echo "ACL grants saved:"
python3 -c 'import json,sys; a=json.load(open(sys.argv[1])); print("   owner:", a["Owner"].get("ID")); [print("  ", g["Grantee"].get("DisplayName"), g["Permission"]) for g in a["Grants"]]' "$ACL_FILE"
echo
echo "To restore (do not run unless undoing a change):"
echo "  aws --endpoint-url $ENDPOINT s3api put-bucket-policy --bucket $BUCKET --policy file://$POLICY_FILE"
echo "  aws --endpoint-url $ENDPOINT s3api put-bucket-acl --bucket $BUCKET --access-control-policy file://$ACL_FILE"
