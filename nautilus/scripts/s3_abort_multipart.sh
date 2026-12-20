#!/usr/bin/env bash
#
# s3_abort_multipart.sh: abort the pypeit bucket's old, incomplete multipart uploads.
#
# What it does
#   Lists the incomplete multipart uploads in the bucket (all pages), with the date
#   each was started, who started it, and its key.  These uploads never completed:
#   they do not show up in "aws s3 ls", but their parts still use storage.
#   Without --execute (the default) it stops there and changes nothing.
#   With --execute it runs abort-multipart-upload on every upload started more than
#   MIN_AGE_DAYS (7) days ago, so that an upload in progress is not killed, and then
#   lists what remains.
#
#   Aborting cannot be undone, but it removes only the stored parts of uploads that
#   never completed.  No finished object is touched: a completed upload is no longer
#   a multipart upload and does not appear in the list.  If the same key also exists
#   as a finished object, that object is unaffected.
#
#   It stops on the first failed abort.  Re-running is safe: aborted uploads are
#   gone from the list, so only the rest are tried.
#
# Undo: none possible (see above).  Nothing that was ever usable is lost.
#
# Usage
#   nautilus/scripts/s3_abort_multipart.sh [--execute]
#
# Credentials: the caller's default aws profile (the bucket owner's; the owner can
# abort uploads started by other users).

set -euo pipefail

ENDPOINT=https://s3-west.nrp-nautilus.io
BUCKET=pypeit
MIN_AGE_DAYS=7
EXECUTE=0

while [ $# -gt 0 ]; do
    case $1 in
        --execute) EXECUTE=1 ;;
        -h|--help) sed -n '2,30p' "$0"; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; exit 2 ;;
    esac
    shift
done

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# Print a command (to stderr), then run it.
run() {
    echo "+ $*" >&2
    "$@"
}

# List the uploads into $TMP/uploads.json.  The aws CLI follows every page itself.
list_uploads() {
    run aws --endpoint-url "$ENDPOINT" s3api list-multipart-uploads --bucket "$BUCKET" \
        --output json > "$TMP/uploads.json"
}

# Summarize $TMP/uploads.json.  With "old", write the uploads older than MIN_AGE_DAYS
# as NUL-separated records (upload id, key) to stdout instead.
uploads_tool() {
    python3 - "$1" "$TMP/uploads.json" "$MIN_AGE_DAYS" <<'EOF'
import datetime, json, sys
from pathlib import Path

mode, path, min_age = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3])
text = path.read_text().strip()
uploads = [] if len(text) == 0 else json.loads(text).get('Uploads', []) or []
now = datetime.datetime.now(datetime.timezone.utc)
cutoff = now - datetime.timedelta(days=min_age)

def started(u):
    return datetime.datetime.fromisoformat(u['Initiated'].replace('Z', '+00:00'))

old = [u for u in uploads if started(u) < cutoff]
if mode == 'old':
    for u in old:
        sys.stdout.write(u['UploadId'] + '\0' + u['Key'] + '\0')
    sys.exit(0)

for u in sorted(uploads, key=lambda u: u['Initiated']):
    who = (u.get('Initiator') or {}).get('ID') or (u.get('Owner') or {}).get('ID')
    flag = '' if started(u) < cutoff else '   (recent: kept)'
    print(f'  {u["Initiated"][:10]}  {who:<14}  {u["Key"]!r}{flag}')
by_who = {}
for u in uploads:
    who = (u.get('Initiator') or {}).get('ID') or (u.get('Owner') or {}).get('ID')
    by_who[who] = by_who.get(who, 0) + 1
print()
print(f'{len(uploads)} incomplete uploads; {len(old)} started more than {min_age} days '
      f'ago.  By initiator: {by_who}')
EOF
}

echo "== Incomplete multipart uploads in s3://$BUCKET"
list_uploads
uploads_tool show
echo

if [ $EXECUTE -eq 0 ]; then
    echo "Dry run: nothing was changed.  Re-run with --execute to abort the uploads"
    echo "started more than $MIN_AGE_DAYS days ago."
    exit 0
fi

uploads_tool old > "$TMP/old.bin"
n=0
while IFS= read -r -d '' upload_id && IFS= read -r -d '' key; do
    run aws --endpoint-url "$ENDPOINT" s3api abort-multipart-upload --bucket "$BUCKET" \
        --key "$key" --upload-id "$upload_id"
    n=$((n + 1))
done < "$TMP/old.bin"
echo
echo "Aborted $n uploads."
echo

echo "== Remaining incomplete multipart uploads"
list_uploads
uploads_tool show
