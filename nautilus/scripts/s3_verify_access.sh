#!/usr/bin/env bash
#
# s3_verify_access.sh: check that the pypeit bucket allows anonymous reads but not
# anonymous listing, uploads, or deletes.
#
# What it does
#   Runs these checks and prints PASS or FAIL for each:
#     1. anonymous GET and HEAD of RAW_DATA/manifest.json return 200;
#     2. anonymous HEAD of a recent object under Reports/ that has no public-read
#        object ACL returns 200 (so the bucket policy, not an object ACL, grants
#        the read; the object is picked from a listing at run time);
#     3. anonymous listing of the bucket returns 403;
#     4. anonymous PUT of a new key policy-test-<timestamp> returns 403 (if it
#        succeeds, the object is deleted again with credentials);
#     5. anonymous DELETE is refused: a throwaway object is uploaded under Logs/
#        with credentials, an anonymous DELETE is sent (expect 403), head-object
#        confirms the object is still there, and it is removed with credentials.
#        The upload and removal also show that owner writes still work.
#   Exits 0 if every check passed, 1 otherwise.  The output is also written to
#   $HOME/pypeit_s3_backup/verify_<UTC timestamp>.log.
#
#   Checks 4 and 5 write to the bucket, but only the script's own test objects,
#   which it removes before it exits (also on error or interrupt).  So there is no
#   --execute option.  --read-only skips checks 4 and 5; nothing is written then.
#
# Undo: nothing to undo.  If the script is killed hard (kill -9), remove any
#   left-over test objects:
#     aws --endpoint-url https://s3-west.nrp-nautilus.io s3 ls s3://pypeit/policy-test-
#     aws --endpoint-url https://s3-west.nrp-nautilus.io s3 ls s3://pypeit/Logs/policy-test-
#
# Usage
#   nautilus/scripts/s3_verify_access.sh [--read-only]
#
# Credentials: the caller's default aws profile, for the listing, the object-ACL
# check, and the test objects.  The anonymous requests are made with curl.

set -uo pipefail

ENDPOINT=https://s3-west.nrp-nautilus.io
BUCKET=pypeit
STAMP=$(date -u +%Y%m%dT%H%M%SZ)
READ_ONLY=0

while [ $# -gt 0 ]; do
    case $1 in
        --read-only) READ_ONLY=1 ;;
        -h|--help) sed -n '2,38p' "$0"; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; exit 2 ;;
    esac
    shift
done

LOG_DIR=$HOME/pypeit_s3_backup
mkdir -p "$LOG_DIR"
LOG=$LOG_DIR/verify_$STAMP.log
exec > >(tee "$LOG") 2>&1

TMP=$(mktemp -d)
PUT_KEY=policy-test-$STAMP
DEL_KEY=Logs/policy-test-$STAMP
CREATED=()       # test objects that may exist and must be removed

FAILED=0

# Print a command (to stderr, so it never mixes with captured output), then run it.
run() {
    echo "+ $*" >&2
    "$@"
}

# Remove any test object this script may have created.
cleanup() {
    for key in "${CREATED[@]+"${CREATED[@]}"}"; do
        if [ -z "$key" ]; then continue; fi
        echo "+ aws --endpoint-url $ENDPOINT s3api delete-object --bucket $BUCKET --key $key"
        aws --endpoint-url "$ENDPOINT" s3api delete-object --bucket "$BUCKET" --key "$key" \
            > /dev/null 2>&1 || echo "WARNING: could not remove s3://$BUCKET/$key; remove it by hand."
    done
    rm -rf "$TMP"
}
trap cleanup EXIT

result() {    # result NAME EXPECTED GOT [extra]
    if [ "$2" = "$3" ]; then
        echo "PASS  $1 (expected $2, got $3)"
    else
        echo "FAIL  $1 (expected $2, got $3) ${4:-}"
        FAILED=1
    fi
}

# Anonymous request; prints the HTTP status code.
anon() {    # anon METHOD URL [curl args...]
    local method=$1 url=$2
    shift 2
    echo "+ curl -s -o /dev/null -w '%{http_code}' -X $method $* $url" >&2
    curl -s -o /dev/null -m 60 -w '%{http_code}' -X "$method" "$@" "$url"
}

# URL-encode an object key (keep the slashes).
urlkey() {
    python3 -c 'import sys, urllib.parse; print(urllib.parse.quote(sys.argv[1], safe="/"))' "$1"
}

echo "s3_verify_access.sh  $STAMP  bucket s3://$BUCKET at $ENDPOINT"
echo

echo "== Live policy (for the record)"
run aws --endpoint-url "$ENDPOINT" s3api get-bucket-policy --bucket "$BUCKET" \
    --query Policy --output text || { echo "ERROR: cannot read the policy"; exit 1; }
echo

echo "== 1. Anonymous read of RAW_DATA/manifest.json"
code=$(anon GET "$ENDPOINT/$BUCKET/RAW_DATA/manifest.json")
result "anonymous GET RAW_DATA/manifest.json" 200 "$code"
code=$(anon HEAD "$ENDPOINT/$BUCKET/RAW_DATA/manifest.json" -I)
result "anonymous HEAD RAW_DATA/manifest.json" 200 "$code"
echo

echo "== 2. Anonymous read of an object readable only through the policy"
# The most recent objects under Reports/, newest first.
run aws --endpoint-url "$ENDPOINT" s3api list-objects-v2 --bucket "$BUCKET" \
    --prefix Reports/ --query 'Contents[].[LastModified,Key]' --output text \
    > "$TMP/reports.txt" || { echo "ERROR: cannot list Reports/"; exit 1; }
sort -r "$TMP/reports.txt" | head -20 | cut -f2- > "$TMP/recent.txt"
POLICY_KEY=""
while IFS= read -r key; do
    grants=$(aws --endpoint-url "$ENDPOINT" s3api get-object-acl --bucket "$BUCKET" \
        --key "$key" --query 'Grants[].Grantee.URI' --output text 2>/dev/null) || continue
    case $grants in
        *AllUsers*) continue ;;
        *) POLICY_KEY=$key; break ;;
    esac
done < "$TMP/recent.txt"
if [ -z "$POLICY_KEY" ]; then
    echo "FAIL  no recent Reports/ object without a public-read ACL was found"
    FAILED=1
else
    echo "Object without a public-read ACL: $POLICY_KEY"
    code=$(anon HEAD "$ENDPOINT/$BUCKET/$(urlkey "$POLICY_KEY")" -I)
    result "anonymous HEAD of a policy-readable object" 200 "$code"
fi
echo

echo "== 3. Anonymous listing of the bucket"
code=$(anon GET "$ENDPOINT/$BUCKET")
result "anonymous list of s3://$BUCKET" 403 "$code"
echo

if [ $READ_ONLY -eq 1 ]; then
    echo "== 4, 5 skipped (--read-only)"
else
    echo "== 4. Anonymous upload"
    code=$(anon PUT "$ENDPOINT/$BUCKET/$PUT_KEY" --data "anonymous upload test $STAMP")
    if [ "$code" != 403 ]; then
        # It may have been written; make sure it is removed.
        CREATED+=("$PUT_KEY")
    fi
    result "anonymous PUT $PUT_KEY" 403 "$code"
    echo

    echo "== 5. Anonymous delete"
    echo "delete test $STAMP" > "$TMP/del.txt"
    if run aws --endpoint-url "$ENDPOINT" s3api put-object --bucket "$BUCKET" --key "$DEL_KEY" \
            --body "$TMP/del.txt" > /dev/null; then
        CREATED+=("$DEL_KEY")
        echo "PASS  credentialed upload of $DEL_KEY"
        code=$(anon DELETE "$ENDPOINT/$BUCKET/$DEL_KEY")
        result "anonymous DELETE $DEL_KEY" 403 "$code"
        if run aws --endpoint-url "$ENDPOINT" s3api head-object --bucket "$BUCKET" \
                --key "$DEL_KEY" > /dev/null 2>&1; then
            echo "PASS  $DEL_KEY still exists after the anonymous DELETE"
        else
            echo "FAIL  $DEL_KEY is gone after the anonymous DELETE"
            FAILED=1
        fi
        if run aws --endpoint-url "$ENDPOINT" s3api delete-object --bucket "$BUCKET" \
                --key "$DEL_KEY" > /dev/null; then
            echo "PASS  credentialed delete of $DEL_KEY"
            KEEP=()
            for key in "${CREATED[@]+"${CREATED[@]}"}"; do
                if [ "$key" != "$DEL_KEY" ]; then KEEP+=("$key"); fi
            done
            CREATED=("${KEEP[@]+"${KEEP[@]}"}")
        else
            echo "FAIL  credentialed delete of $DEL_KEY"
            FAILED=1
        fi
    else
        echo "FAIL  credentialed upload of $DEL_KEY (owner writes do not work)"
        FAILED=1
    fi
fi
echo

if [ $FAILED -eq 0 ]; then
    echo "ALL CHECKS PASSED"
else
    echo "SOME CHECKS FAILED"
fi
echo "Log: $LOG"
exit $FAILED
