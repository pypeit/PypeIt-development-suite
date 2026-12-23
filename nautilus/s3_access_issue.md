# Public write access to the `pypeit` S3 bucket on Nautilus

## Summary

The `pypeit` bucket on the Nautilus S3 storage (`https://s3-west.nrp-nautilus.io`) has a
bucket policy that lets **anyone, without credentials, upload, overwrite, or delete any
object in the bucket**; an anonymous upload succeeded on 2026-12-18 (see below).  The
policy, as read on 2026-12-18:

```
% aws s3api get-bucket-policy --bucket pypeit
{
   "Statement": [
      {
         "Effect": "Allow",
         "Principal": "*",
         "Action": ["s3:GetObject", "s3:DeleteObject", "s3:PutObject"],
         "Resource": "arn:aws:s3:::pypeit/*"
      }
   ]
}
```

This matches a policy file, `s3_pypeit_policy.json`, that was in the dev suite's
`nautilus/` directory from 2022 and was applied with `put-bucket-policy`.  On Ceph,
`"Principal": "*"` includes anonymous requests.  The likely intent was public *read*
access, and `GetObject` alone would have done that.

The policy was read with credentials: the `aws` CLI signs every request unless it is
given `--no-sign-request`.  Reading a bucket's policy needs owner-level permission, so
this check alone doesn't show what an anonymous user can do.

**What is open, and what still needs credentials.**  The policy's `Resource` is
`arn:aws:s3:::pypeit/*`, the objects in the bucket, not the bucket itself:

- **Open to anyone without credentials** (Ceph treats `"Principal": "*"` as including
  anonymous requests, as the tests below confirmed): reading an object (`GetObject`), uploading or
  overwriting one (`PutObject`), and deleting one (`DeleteObject`).
- **Still requires credentials:** listing the bucket, and reading or changing its policy
  or ACL.  These are bucket-level operations, which the policy doesn't grant; reading
  the policy and listing the bucket were confirmed to be refused.

An object's **key** is its name inside the bucket: the part of its URL after the bucket
name.  `https://s3-west.nrp-nautilus.io/pypeit` is the bucket itself; an object's URL is
the endpoint, the bucket, and the key:

```
https://s3-west.nrp-nautilus.io/pypeit/RAW_DATA/manifest.json
└──────── endpoint ───────────┘└bucket┘└──────── key ───────┘
```

S3 has no real folders; the slashes are just characters in the key.

Not being able to list the bucket is weak protection: overwriting or deleting an object
only takes knowing its key, and the public `RAW_DATA/manifest.json` lists every file in
the mirror.  Report keys include a timestamp, so they are harder to guess, but not secret.

**Anonymous upload confirmed (2026-12-18).**  An upload without credentials succeeded:

```
% curl -s -o /dev/null -w '%{http_code}\n' -X PUT --data x https://s3-west.nrp-nautilus.io/pypeit/policy-test
200
```

The test object was then deleted with credentials:

```
aws --endpoint-url https://s3-west.nrp-nautilus.io s3 rm s3://pypeit/policy-test
```

**Bucket-level operations are still closed (checked 2026-12-18).**  Anonymous requests to
read the policy and to list the bucket were both refused with `403` and an
`AccessDenied` error:

```
% curl -s -w '\n%{http_code}\n' 'https://s3-west.nrp-nautilus.io/pypeit?policy'
<?xml version="1.0" encoding="UTF-8"?><Error><Code>AccessDenied</Code>...</Error>
403
% curl -s -w '\n%{http_code}\n' 'https://s3-west.nrp-nautilus.io/pypeit'
<?xml version="1.0" encoding="UTF-8"?><Error><Code>AccessDenied</Code>...</Error>
403
```

So the exposure is exactly what the policy grants: anonymous reads, writes, and deletes
of objects whose keys are known.

(`aws ... s3api get-bucket-policy --no-sign-request` isn't a usable check: the `aws` CLI
fails on the client side with `argument of type 'NoneType' is not a container or
iterable`, without reporting the server's answer.)

**What is exposed:** everything under `pypeit/*`.  That includes the mirror of `RAW_DATA`
(`pypeit/RAW_DATA/`) and its manifest, which the new cloud test jobs download from; the
test reports and logs (`pypeit/Reports/`, `pypeit/Logs/`); and any other files kept there,
such as the telluric grids.

**Anonymous file hosting.**  Uploading needs no knowledge of the bucket's contents:
anyone can upload under a key they make up (as the `policy-test` upload above did), and
then read and delete their own files.  So the bucket can be used as free, anonymous file
hosting, serving arbitrary content (including malware or illegal material) from a
Nautilus address.  It could also fill the bucket's storage, and it would reflect on both
PypeIt and Nautilus.  Because it needs no knowledge of existing keys, it is arguably the
most likely abuse.  Such uploads can be found by listing the bucket with credentials,
e.g. with
`aws --endpoint-url https://s3-west.nrp-nautilus.io s3 ls --recursive s3://pypeit/` and
looking for keys outside the expected prefixes (`RAW_DATA/`, `Reports/`, `Logs/`,
`telluric/`, ...).  **A full listing on 2026-12-18 found nothing unexpected:** it has files
not associated with the dev-suite testing, but all were recognized.  A listing can't show
an existing object that was overwritten under its own key, or one that was deleted; the
modification dates in the listing would show the former.

**Why we can't just delete the policy:** some objects may be publicly readable only
because of this policy.  The `RAW_DATA` mirror's files are uploaded with a `public-read`
ACL, so they don't need it.  The reports, and possibly files PypeIt downloads (e.g. the
telluric grids), may have been uploaded without that ACL.  Deleting the policy could break
anonymous reads of those files.  The safer fix is to keep `GetObject` and drop `PutObject`
and `DeleteObject`.

**Questions for the person who set up the bucket:**

- Was public write access intended for anything, e.g. uploads from a tool or account that
  has no grant in the bucket ACL?
- Which user owns the credentials in the `prp-s3-credentials` Kubernetes secret, which the
  Nautilus jobs use to upload, and does that user have a grant in the bucket ACL?
- Which files are meant to be readable without credentials?

## Proposed next steps

### 1. Check who can still write once the policy changes

Credentialed writes should come from the bucket ACL; the old setup notes granted full
control to named Nautilus users that way:

```
aws --endpoint-url https://s3-west.nrp-nautilus.io s3api get-bucket-acl --bucket pypeit
```

Make sure the user behind the `prp-s3-credentials` secret is a grantee.  If it isn't, the
jobs' uploads only work today because of the open policy, and they will fail after the
change until a grant is added.

### 2. Replace the policy with a read-only one

```
cat > /tmp/pypeit_read_policy.json <<'EOF'
{
  "Statement": [
    {
      "Effect": "Allow",
      "Principal": "*",
      "Action": ["s3:GetObject"],
      "Resource": "arn:aws:s3:::pypeit/*"
    }
  ]
}
EOF
aws --endpoint-url https://s3-west.nrp-nautilus.io s3api put-bucket-policy --bucket pypeit --policy file:///tmp/pypeit_read_policy.json
aws --endpoint-url https://s3-west.nrp-nautilus.io s3api get-bucket-policy --bucket pypeit
```

### 3. Check that it worked

- **Anonymous reads still work** (should return 200):

  ```
  curl -sI https://s3-west.nrp-nautilus.io/pypeit/RAW_DATA/manifest.json
  ```

- **Anonymous writes are refused** (should return `AccessDenied`):

  ```
  curl -s -X PUT --data x https://s3-west.nrp-nautilus.io/pypeit/policy-test
  ```

- **Credentialed writes still work:**

  ```
  aws --endpoint-url https://s3-west.nrp-nautilus.io s3 cp <small file> s3://pypeit/Logs/policy-test
  aws --endpoint-url https://s3-west.nrp-nautilus.io s3 rm s3://pypeit/Logs/policy-test
  ```

- **The jobs' credentials still work.**  The cheapest check is a dry run of the mirror
  update job.  It writes nothing to the mirror, but it uploads its log to
  `s3://pypeit/Logs/` with the `prp-s3-credentials` secret.  From a PypeIt-test checkout
  (`--dev_fork` is needed until `pypeit/PypeIt-test` is published):

  ```
  pypeit_test kube mirror mirror_dry.yaml --dry_run --dev_fork <PypeIt-test repository URL>
  kubectl -n pypeit create -f mirror_dry.yaml
  ```

### 4. Possible tampering

There's no way to tell whether anyone has used the open access.

- **The `RAW_DATA` mirror repairs itself.**  The next mirror update compares every file by
  checksum against the authoritative copy on Google Drive and replaces anything that
  differs.
- **Everything else can't be verified that way:** older reports, logs, and any other files
  in the bucket.

## Related access issues

A review of the setup instructions turned up four more issues.  None is known to have
been exploited; they are listed here so that the fix for the bucket policy can cover
them too.

### 5. Granting bucket access with `--grant-full-control`

The old setup notes add a user with:

```
aws --endpoint-url https://s3-west.nrp-nautilus.io s3api put-bucket-acl --bucket pypeit --grant-full-control id=<user>,id=<user>,...
```

- **It replaces the whole ACL.**  Any grantee left off the list, and any grant of
  another kind, is silently removed.
- **`FULL_CONTROL` includes `WRITE_ACP`**, the right to change the ACL.  Every grantee
  can therefore grant access to anyone else.

Safer: `--grant-read` and `--grant-write` for ordinary users, with full control kept for
the owner, and every grant that `get-bucket-acl` lists, including the owner's, copied
into the new ACL.  **Question:** who currently has full control, and does each of them
need it?

### 6. The Google Drive service account has more access than it needs

The mirror job reads `RAW_DATA` from Google Drive through a service account (the
`devsuite-rawdata` Kubernetes secret).  It only reads, but:

- the `rclone` remote it uses asked for the full `drive` scope (read and write).  This is
  being changed to `drive.readonly` in PypeIt-test, to be confirmed by the next mirror
  run;
- the setup notes don't say to share the folder with the service account as **Viewer**.
  If it was shared as Editor, a leaked key could change or delete the authoritative
  `RAW_DATA`.

**To check:** the service account's role on the shared `RAW_DATA` folder; if it is
Editor, change it to Viewer.

### 7. Handling the service account's key

The setup notes create a JSON key and store it in the `devsuite-rawdata` secret, but
don't say to:

- delete the downloaded key file once the secret is created;
- delete the old key in the Google Cloud console when a new one replaces it.  Old keys
  stay valid until deleted.

**To check:** the service account's keys in the Google Cloud console (IAM and Admin,
Service Accounts, Keys).  Only the key in the current secret should exist.

### 8. Jobs run code from any repository with write credentials mounted

The Nautilus test and mirror jobs clone PypeIt and PypeIt-test from a repository and
branch given when the job is written (any fork), install them, and run them with the
S3 credentials (`prp-s3-credentials`) mounted; the mirror job also mounts the Google
Drive key.  So a job run from an untrusted branch, e.g. a contributor's pull request,
gives that code write access to the whole bucket, and read access to the Drive key.

- **Minimum:** submit jobs only from trusted repositories and branches, and say so in
  the documentation.
- **Better:** separate S3 users with limited rights: one for the test jobs that can
  write only `pypeit/Reports/*` and `pypeit/Logs/*`, and one for the mirror job that can
  write only `pypeit/RAW_DATA/*`.  **Question:** can Nautilus's Ceph storage provide such
  users (e.g. with user-specific bucket policy statements)?

**Status (2026-12-19):** the minimum is done: a warning was added to the Nautilus
section of the dev suite's `README.rst`.  The credentials in `prp-s3-credentials` are
the bucket owner's (`profx`), so they have full control, not just write access.  A
limited S3 user for the jobs is a separate, later task; it is not part of the current
fix of the bucket policy and ACL.

Also, anyone with access to the `pypeit` namespace can read both secrets.  This is
normal for Kubernetes, but it means namespace membership is access to the bucket and the
Google Drive.

## Resolution (2026-12-19)

The open bucket policy was replaced on 2026-12-19 and the bucket ACL tightened the same
day.  The work, and the discussion behind each decision, is logged in the dev suite's
`claude_prompts/nautilus.md` ("s3 security").  The scripts used are in
`nautilus/scripts/`; the procedures for future changes are in `nautilus/README_s3`.

### What was changed

| What | Before | After |
|---|---|---|
| Bucket policy | `GetObject`, `PutObject`, `DeleteObject` for `*` | `GetObject` for `*` only |
| Bucket ACL | `FULL_CONTROL` for `profx` (owner), `westfall`, `bradpholden`, `tbowerslowelledu`, and one CILogon user | `FULL_CONTROL` for `profx` and `westfall`; `READ` + `WRITE` for the other three |
| Incomplete multipart uploads | 83 (2022-04 to 2025-05) | 0 (aborted) |
| `nautilus/s3_pypeit_policy.json` | the open policy | the read-only policy |
| `nautilus/README_s3` | applied the open policy; replaced the ACL with `--grant-full-control` | current procedures, using the scripts |
| `nautilus/README_gdrive` | silent on the key and the Drive role | delete the key file once the secret exists, share as Viewer, delete replaced keys |
| `nautilus/rclone.conf` | `scope = drive` | `scope = drive.readonly` |
| Dev suite `README.rst` | | warning: submit Nautilus jobs only from trusted repositories and branches |

Nobody was added to or removed from the ACL.  Before the change, the policy and ACL
were saved with `nautilus/scripts/s3_backup_access.sh`, so the old state can be
restored (not recommended for the policy).

### What was verified

- **Anonymous access** (`nautilus/scripts/s3_verify_access.sh`, 2026-12-19): reads of
  `RAW_DATA/manifest.json` and of a `Reports/` object that has no `public-read` object
  ACL return `200`; listing the bucket, an anonymous `PUT`, and an anonymous `DELETE`
  return `403`, and the object survives the `DELETE`.  A `telluric/` grid also reads
  `200`.
- **Owner writes still work**: the same script uploaded and deleted a test object with
  the owner's credentials.  The dev-suite jobs use those credentials, so their uploads
  are unaffected.
- **The ACL read-back** matches the intended grants; Ceph accepted the grant for the
  CILogon user id.
- **The service account's Drive role** (item 6): it is a reader on `RAW_DATA` and
  `CALIBS`, the only folders shared with it among those the folder owner can see, and is
  a writer or owner on nothing.  No change was needed.
- **Stray key files**: none found on the folder owner's laptop.

### Still open

- **A limited S3 user for the jobs** (item 8).  The jobs run with the owner's
  credentials, which have full control of the bucket.  Until a limited user exists,
  jobs must only be submitted from trusted repositories and branches.
- **Adding `rcooke`** once his Nautilus S3 user id is known
  (`nautilus/scripts/s3_set_acl.py --add <id>`).
- **A test by a `READ` + `WRITE` grantee.**  Only a non-owner can confirm that those
  grants allow uploads and deletes; not yet done.
- **The `drive.readonly` scope is untested.**  It takes effect only when a job runs
  from a dev-suite branch that has the change; check the next such job's Drive
  download.
- **The service account's keys** (item 7) could not be audited: the Google Cloud
  project that holds the account (`pypeit-devsuite`) is not visible to the folder
  owner's Google accounts, and its owner is not known.  The key in the
  `devsuite-rawdata` secret dates from 2022-12-22.  The risk is low (the account can
  only read folders that are already readable by anyone with the link), and the folder
  owner can cut off every key at once by removing the account from the folders'
  sharing.  Decision: replace the account with one in a project the PypeIt team
  controls, as a separate task.
- **Past tampering cannot be ruled out** for anything outside `RAW_DATA/`.  The mirror
  repairs `RAW_DATA/` by checksum on its next update; older reports, logs, and the other
  prefixes cannot be checked that way.  An owner-by-prefix listing on 2026-12-19 found
  only known users and plausible dates, which is weak evidence, and deletions leave no
  trace.
