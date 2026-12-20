#!/usr/bin/env bash
#
# gdrive_key_id.sh: show which Google service-account key the dev-suite jobs use.
#
# What it does
#   Reads the devsuite-rawdata Kubernetes secret (namespace pypeit, data field
#   credentials), which holds the JSON key of the Google Drive service account, and
#   prints only:
#     - the secret's creation date;
#     - the key's private_key_id and the service account's client_email.
#   The key passes through a pipe straight into python and is never printed or
#   written to disk.  Compare the printed key id with the keys listed in the Google
#   Cloud console (IAM and Admin, Service Accounts, the account, Keys): that one is
#   in use; any other key can be deleted.
#
# Read-only: it changes nothing, so it has no --execute option.
# Undo: nothing to undo.
#
# Usage
#   nautilus/scripts/gdrive_key_id.sh
#
# Credentials: the caller's kubectl context (needs read access to secrets in the
# pypeit namespace).

set -euo pipefail

NAMESPACE=pypeit
SECRET=devsuite-rawdata

# Print a command (to stderr), then run it.
run() {
    echo "+ $*" >&2
    "$@"
}

created=$(run kubectl -n "$NAMESPACE" get secret "$SECRET" \
    -o jsonpath='{.metadata.creationTimestamp}')
echo "Secret $NAMESPACE/$SECRET created: $created"

echo "+ kubectl -n $NAMESPACE get secret $SECRET -o jsonpath='{.data.credentials}' | base64 --decode | python3 (prints private_key_id and client_email only)" >&2
kubectl -n "$NAMESPACE" get secret "$SECRET" -o jsonpath='{.data.credentials}' \
    | base64 --decode \
    | python3 -c '
import json, sys
key = json.load(sys.stdin)
print("Service account:", key.get("client_email"))
print("Key type:       ", key.get("type"))
print("private_key_id: ", key.get("private_key_id"))
'
