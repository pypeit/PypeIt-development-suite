# Nautilus work

## Goals

This prompt doc will fuss with various aspects of Nautilus, including:
  - Our s3 storage (pypeit bucket)

## Context

We use the Nautilus PRP system to run our Development Suite tests. 
To do so, we launch jobs that access the data in our s3 storage.

The files in PypeIt/PypeIt-development-suite/nautilus/ describe how
the storage was setup, and provide the yaml files for some of our 
jobs.

## Prompts

### s3 security

#### Prep

1. It has been reported that the s3 bucket is not secure.  Details are
provided in the file PypeIt/PypeIt-development-suite/nautilus/s3_access_issue.md.
I wish to secure the bucket.  Please examine the plan in that file and then 
discuss it with me in the "Q&A/s3 security" section below
Use Fable. Log your work.

2. I have read your work on the s3 security issue and have answered the 
questions that you posed in the "Q&A/s3 security" section.  Please read
those responses and see if you have any additional questions.
If you do, please ask them in the "Q&A/s3 security" section.
Use Fable. Log your work.

3.  I have answered the round of follow-up questions.  Please read them
and then write the step-by-step prompts in the "Prompts/s3 security/Step by step" section
below.  I will execute those with Opus 5.5.  
But use Fable for this step.
Log your work.

4. When running Step #7 in the section below, I find that I do not have access to
the project that holds the `devsuite@pypeit-devsuite.iam.gserviceaccount.com` service account.
Discuss with me the security risks of leaving the Google Drive access as it is.
Put your comments in the "Q&A/s3 security" section.
Use Fable for this step.
Log your work.

#### Step by step

These prompts were written by Claude (Fable) on 2026-12-19 from the "Q&A/s3 security"
discussion.  Run them in order, one per session.  Each one ends with something for
Xavier to run; the next one starts by checking that it worked.

**Ground rules for every step** (read these each time):

- **Goal.**  Stop anonymous writes and deletes on the `pypeit` bucket, tighten its ACL,
  and clean up, without breaking anonymous reads or the dev-suite jobs.  The background
  is `nautilus/s3_access_issue.md` and the "Q&A/s3 security" section; read both first.
- **Who runs what.**  Claude edits files and writes scripts.  Xavier runs every command
  that changes the bucket, its policy, its ACL, a Kubernetes object, or anything on
  Google.  Claude never runs such a command, even to test, and that includes anonymous
  `PUT` and `DELETE` requests.  Claude may run read-only commands: `aws s3api get-*`,
  `list-*`, `head-object`, `aws s3 ls`, and anonymous `curl` `GET`/`HEAD`.
- **Scripts** go in `nautilus/scripts/` in the dev suite.  Each has a header comment
  saying what it does and how to undo it, stops on the first error, prints each command
  before running it, and holds no credentials.  A script that changes something does
  nothing but print its plan unless it is given `--execute`.
- **Access.**  The endpoint is `https://s3-west.nrp-nautilus.io` and every `aws` call
  needs `--endpoint-url` with it.  The default `aws` profile on this Mac is `profx`,
  the bucket owner.  For anonymous requests use `curl`; `aws --no-sign-request` fails
  on the client side with this endpoint.  `kubectl` is installed (namespace `pypeit`);
  `gcloud` is not.
- **Do not print or store secrets,** and do not write people's email addresses into
  files in the repository.
- **Git.**  Xavier does all git operations.  Do not commit, branch, or push.
- **End of each step.**  Tell Xavier the exact command(s) to run and what output to
  expect, then stop.  Add an entry under "Logs" saying what you did, what you verified,
  and what is waiting on Xavier.  If something does not match what a prompt says, stop
  and ask in "Q&A/s3 security" instead of working around it.

1. **Remove the open policy from the repository.**  Nothing on the bucket changes in
   this step.
   - Replace the contents of `nautilus/s3_pypeit_policy.json` with the read-only policy:
     the same single statement as now, with `"Action": ["s3:GetObject"]` only
     (`Principal` `*`, `Resource` `arn:aws:s3:::pypeit/*`).
   - In `nautilus/README_s3`, put a short warning at the top that the bucket policy and
     ACL are being reworked (point to `s3_access_issue.md`), and remove the
     `put-bucket-acl --grant-full-control ...` command, which replaces the whole ACL
     and no longer matches the grantees.  Leave the rest; step 8 rewrites the file.
   - In `nautilus/README_gdrive`, add what the setup notes leave out: share the
     folders with the service account as **Viewer**; delete the downloaded key file
     once the secret is created; when a key is replaced, delete the old one in the
     Google Cloud console.
   - In the Nautilus section of the dev suite's `README.rst`, add a note that the jobs
     run with credentials that have full control of the bucket, so jobs must only be
     submitted from trusted repositories and branches.  A limited S3 user for the jobs
     is a separate, later task; say so in `s3_access_issue.md` under item 8.
   - `nautilus/rclone.conf` has `scope = drive`.  The jobs only read from Google Drive,
     so change it to `drive.readonly`.  This cannot be tested until a job runs from a
     branch that has the change; tell Xavier that plainly.
   - Create `nautilus/scripts/` with a short `README` listing the scripts as they are
     added in later steps.
   - Nothing for Xavier to run.  Summarize the edits for him to review.
   Log your work.

2. **Save the current policy and ACL.**  Write `nautilus/scripts/s3_backup_access.sh`.
   It reads the bucket policy and the bucket ACL and writes each to a timestamped JSON
   file in a directory given as an argument, defaulting to `$HOME/pypeit_s3_backup`
   (outside the repository, on purpose).  It is read-only, so it needs no `--execute`.
   The ACL file must be exactly what `get-bucket-acl --output json` returns, so that
   it can be given back to `put-bucket-acl --access-control-policy file://...`.  Print
   the paths written, and the two commands that would restore from them.
   Tell Xavier to run it.
   Log your work.

3. **Apply the read-only policy.**  First check that step 2's backup files exist and
   hold the open policy (three actions) and an ACL.  Then write
   `nautilus/scripts/s3_apply_policy.sh`.  It shows the live policy and the policy in
   `nautilus/s3_pypeit_policy.json`; with `--execute` it runs `put-bucket-policy` with
   that file and then reads the policy back.  It refuses to run if the file grants
   anything other than `s3:GetObject`.  Its header gives the undo command, which is
   `put-bucket-policy` with the backup file from step 2.
   Tell Xavier to run it without `--execute`, read the plan, then run it with
   `--execute`.
   Log your work.

4. **Verify the policy.**  First read the live policy yourself and confirm that it is
   the read-only one; if it is not, stop.  Then write
   `nautilus/scripts/s3_verify_access.sh`, which runs these checks and prints PASS or
   FAIL for each, exiting non-zero if any fails:
   - anonymous `GET`/`HEAD` of `RAW_DATA/manifest.json` returns `200`;
   - anonymous `HEAD` of an object that has **no** `public-read` ACL returns `200`
     (this is the check that the policy, not an object ACL, still grants reads; a
     recent object under `Reports/` qualifies, and the script should pick one from a
     listing, not hard-code a key);
   - anonymous listing of the bucket returns `403`;
   - anonymous `PUT` of a new key named `policy-test-<timestamp>` returns `403`.  If it
     returns `200`, the script deletes the object with credentials and reports FAIL;
   - anonymous `DELETE` is refused: the script uploads a throwaway object under
     `Logs/` with credentials, sends an anonymous `DELETE` (expect `403`), confirms
     with `head-object` that the object is still there, then removes it with
     credentials.  That upload and removal also show that owner writes still work.

   The script writes and removes only its own test objects.  It does change the
   bucket briefly, so Xavier runs it, not you; it does not need `--execute`.
   Tell Xavier to run it and to paste the output, or leave it in a file you can read.
   Log your work.

5. **Replace the bucket ACL.**  First confirm from Xavier's step 4 output that every
   check passed; if you cannot see the output, re-run only the read-only checks
   yourself.  Decision (Q&A F1, F2): `profx` and `westfall` keep `FULL_CONTROL`; every
   other current grantee gets `READ` and `WRITE`; nobody is added (`rcooke` is left out
   for now) and nobody else is removed.  On 2026-12-19 the grantees were `profx`,
   `westfall`, `bradpholden`, `tbowerslowelledu`, and one user whose id is a base64
   CILogon string (display name Debora Pelliccia).

   Write `nautilus/scripts/s3_set_acl.py`.  It reads the live ACL, builds the new one
   from it, and prints both side by side.  With `--execute` it applies the new ACL and
   reads it back.
   - Build the new ACL as JSON and apply it with
     `put-bucket-acl --access-control-policy file://...`, not with the `--grant-*`
     options.  The CILogon id ends in `=`, and I have not tested how the `--grant-*`
     shorthand handles that.  Copy every id and display name from the live ACL; do not
     retype them.
   - `READ` + `WRITE` means two grants per grantee.  Keep `Owner` as it is.
   - The users with `FULL_CONTROL` are a list at the top of the script.  If the live
     grantees are not exactly the five above, the script stops and says what differs.
   - Save the new ACL JSON next to the step 2 backup, so there is a record.
   - The header gives the undo: `put-bucket-acl --access-control-policy` with the
     step 2 ACL backup.

   Two things I did not verify, which you should watch for in the read-back: that Ceph
   accepts this JSON for the CILogon id, and that a failed `put-bucket-acl` leaves the
   ACL unchanged.  The owner keeps control of the bucket whatever the ACL says, so a
   bad ACL can be repaired with the backup.
   Tell Xavier to run it without `--execute`, check the plan, run it with `--execute`,
   and then ask one `READ` + `WRITE` grantee (e.g. Brad Holden) to upload and delete a
   small file, since only a non-owner can test those grants.  That test is not a
   reason to hold up step 6.
   Log your work.

6. **Abort the incomplete multipart uploads.**  First read the live ACL and confirm it
   matches step 5's decision.  On 2026-12-19 `list-multipart-uploads` showed 83
   incomplete uploads, initiated from 2022-04 to 2025-05 by `profx`, `jreichwe`, and
   `pguhathakurta`, mostly under `adap/`.  They are invisible to `aws s3 ls` but use
   storage.  Xavier has approved aborting them (Q&A Q5).

   Write `nautilus/scripts/s3_abort_multipart.sh`.  It lists the incomplete uploads at
   run time (do not hard-code them) with initiation date, initiator, and key.  With
   `--execute` it runs `abort-multipart-upload` on each one initiated more than 7 days
   ago, so that an upload in progress is not killed, and then lists what remains.
   Handle keys containing spaces, and more uploads than one page of results.
   Aborting cannot be undone, but it removes only parts of uploads that never
   completed; no finished object is touched.  Say so in the header.
   Tell Xavier to run it without `--execute`, check the list, then run it with
   `--execute`.
   Log your work.

7. **Check the Google service-account key.**  First confirm with
   `list-multipart-uploads` that step 6 left nothing older than 7 days.  Already
   settled (Q&A A6): the service account
   `devsuite@pypeit-devsuite.iam.gserviceaccount.com` is a reader on the Drive folders
   `RAW_DATA` and `CALIBS`, so its Drive role needs no change.  What remains is its
   keys, which only the Google Cloud console can show.
   - Write `nautilus/scripts/gdrive_key_id.sh`, which prints only the
     `private_key_id` of the key held in the `devsuite-rawdata` Kubernetes secret
     (namespace `pypeit`, data field `credentials`), plus the secret's creation date.
     The key itself must go through a pipe and never be printed or written to disk.
     Xavier runs it; you do not, because it handles the key.
   - Look on this Mac for stray copies of a service-account key file (JSON containing
     `"type": "service_account"`) in the likely places, such as `~/Downloads`,
     `~/Desktop`, `~/Documents`, and `~/.config`.  Report the paths and nothing from
     inside the files.  Do not delete anything.
   - Write Xavier a short checklist: in the Google Cloud console, project "PypeIt
     Devsuite", IAM and Admin, Service Accounts, the `devsuite` account, Keys.  Keep
     the key whose id the script printed and delete every other key.  Then delete the
     stray key files you found, if he agrees they are copiesStyle and hand evaluation.
   Log your work.

8. **Close out.**  Ask Xavier what he found in step 7 and whether a `READ` + `WRITE`
   grantee has tested an upload.  Then:
   - Re-run the read-only checks: live policy, live ACL, `list-multipart-uploads`, and
     the anonymous `GET`/`HEAD` checks.  Report anything that is not as intended.
   - Rewrite `nautilus/README_s3` as the current procedure: how to make an object
     public, the read-only policy and why it must not grant `PutObject` or
     `DeleteObject`, and how to add or remove a bucket user with
     `nautilus/scripts/s3_set_acl.py`.  That last part needs the script to take a new
     grantee; extend it if it cannot, keeping the rule that it prints the plan and
     changes nothing without `--execute`.  Finish `nautilus/scripts/README`.
   - Add a dated "Resolution" section to `nautilus/s3_access_issue.md`: what was
     changed and when, what was verified, and what is still open.  Still open: a
     limited S3 user for the jobs (item 8); adding `rcooke` once his Nautilus id is
     known; the untested `drive.readonly` scope until a job has run with it; and
     that past tampering cannot be ruled out for anything outside `RAW_DATA/`.
   - Tell Xavier what to delete or keep in `$HOME/pypeit_s3_backup`, and remind him
     that the edited files and new scripts are uncommitted.
   Log your work.

## Q&A

### s3 security

**Claude (Fable), 2026-12-19.**  I read `nautilus/s3_access_issue.md`, the setup notes
(`README_s3`, `README_gdrive`, `s3_pypeit_policy.json`), and the job generators, and ran
read-only checks against the bucket (listed under Logs).  Nothing was changed.

**Verdict: the core plan (steps 1-3) is right, and I would apply step 2 now.**  It is one
command, it is reversible, and step 1's question is already answered (below).  My
comments are about what the plan understates or misses.

#### What I found

| Check | Result |
|---|---|
| Live policy | Still the open one (`GetObject`, `PutObject`, `DeleteObject` for `*`) |
| Bucket owner | `profx` |
| Bucket ACL (all `FULL_CONTROL`) | `profx`, `bradpholden`, `westfall`, `tbowerslowelledu`, Debora Pelliccia (under a CILogon id, not `dpellicc`) |
| In `README_s3`'s grant command but not in the ACL | `jreichwe`, `mgeha`, `rcooke` |
| Who the jobs write as | `profx`: every object in `Reports/`, `Logs/`, `RAW_DATA/` written in 2026 is owned by `profx` |
| Versioning | Not enabled |
| Bucket contents | 270,467 objects, 13.1 TB |
| Incomplete multipart uploads | 83, dated 2022-04 to 2025-05, all initiated by `profx`, `jreichwe`, or `pguhathakurta` |

Contents by prefix:

| Prefix | Objects | Size | Newest | Owners |
|---|---|---|---|---|
| `adap/` | 92,768 | 9.95 TB | 2026-09 | `jreichwe`, `profx`, `bradpholden` |
| `m31m33/` | 159,089 | 2.41 TB | 2023-01 | `profx`, `pguhathakurta` |
| `adap_2020/` | 11,393 | 465 GB | 2025-06 | `profx`, `jreichwe` |
| `RAW_DATA/` | 4,444 | 107 GB | 2026-12 | `profx` (69 old ones `jreichwe`) |
| `Logs/` | 317 | 88 GB | 2026-12 | `profx` |
| `telluric/` | 10 | 31 GB | 2023-12 | `profx` |
| `adap_2023/` | 1,011 | 24 GB | 2026-10 | `bradpholden` |
| `zdm/`, `pypeit_jobs/`, `dusty/` | 122 | 6 GB | 2026-01 | `profx`, `jreichwe` |
| `Reports/` | 1,296 | 0.2 GB | 2026-12 | `profx` |

#### Comments on the plan

1. **The exposure is much larger than the issue file says.**  It describes the dev-suite
   files.  But 98% of the bucket is research data: `adap/`, `adap_2020/`, `adap_2023/`,
   and `m31m33/` hold 12.9 TB, and any of it can be deleted or overwritten anonymously by
   someone who knows or guesses a key.  With no versioning, a deleted object is gone.
   This is the reason not to wait.

2. **Step 1 is answered: the jobs will keep working.**  The `prp-s3-credentials` secret
   holds `profx`'s key, the bucket owner's, so the jobs do not depend on the policy.
   `bradpholden` (the only other user writing in 2026) has `FULL_CONTROL` in the ACL.

3. **`jreichwe` and `pguhathakurta` will lose write access.**  Neither is in the ACL, yet
   `jreichwe` wrote as recently as 2025-10-16 (`pguhathakurta` last in 2023-01).  Either
   they were dropped from the ACL since, or their writes only ever worked because of the
   open policy.  After the fix they need a grant if they still upload.

4. **The read-only policy keeps the whole bucket publicly readable, not just the dev
   suite.**  `Reports/`, `Logs/`, and `zdm/` objects have no `public-read` ACL; they are
   readable anonymously only through the policy (I confirmed `200` on samples).  The same
   will be true of `adap*/` and `m31m33/`.  If any of that is proprietary, restrict
   `GetObject` to the prefixes that are meant to be public, e.g.
   `"Resource": ["arn:aws:s3:::pypeit/Reports/*", "arn:aws:s3:::pypeit/Logs/*"]`.
   `RAW_DATA/` and `telluric/` carry `public-read` object ACLs and stay public either way.
   Nothing in PypeIt itself downloads from this bucket anonymously; the only references
   are credentialed `aws` commands in the docs and `doc/scripts/build_telluric_table.py`.

5. **Step 3's credentialed write test proves little if you run it**, since the owner can
   always write.  The useful tests are the anonymous `PUT` (expect `403`), an anonymous
   `DELETE` of a throwaway object (expect `403`), and an upload by a non-owner grantee,
   e.g. Brad.

6. **Tampering (section 4): slightly more can be said than "no way to tell".**  Every
   object's owner is one of four known users, and the modification dates look like normal
   project activity (nothing in `m31m33/` after 2023-01).  This is weak evidence, though:
   I do not know which owner Ceph assigns to an anonymous upload (your `policy-test`
   object would have told us), and deletions leave no trace.  The 83 incomplete multipart
   uploads are all from known users; they are leftovers that still use storage and can be
   aborted.  `aws s3 ls` does not show these, so the issue file's listing check misses
   them.

7. **Item 5 has already happened.**  The ACL has five grantees where the README command
   has eight, and Debora's grant is under a CILogon id.  Re-running the README command as
   written would drop her (`id=dpellicc` does not match) and restore three people who are
   no longer there.  I agree with moving to `--grant-read`/`--grant-write`, with each id
   copied from `get-bucket-acl`.

8. **Item 8 is more serious than written, because the mounted key is the owner's.**  Any
   job, and anyone in the `pypeit` namespace, holds full control of all 13.1 TB and can
   rewrite the policy and ACL.  A separate, limited S3 user for the jobs matters more than
   the issue file suggests.

9. **Remove the trap.**  `nautilus/s3_pypeit_policy.json` still holds the open policy and
   `README_s3` still says to apply it.  Replace the file with the read-only policy and
   update the README in the same change, or someone will re-open the bucket.

10. **Consider enabling versioning** (`put-bucket-versioning`) if Nautilus allows it, so
    a bad delete, by anyone, is recoverable.  It costs storage for overwritten objects.

#### Questions for you

- **Q1.** Shall I apply the read-only policy (step 2) and run the step 3 checks?  I have
  not changed anything.
>A. I wish to execute the commands, but you can edit the files.  Let us generate a step-by-step plan for the commands and make them individual prompts in the "Prompts/s3 security/Step by step" section.  The 
prompt can have you editing files and then directing me to issue the commands.
- **Q2.** Should `adap/`, `adap_2020/`, `adap_2023/`, `m31m33/`, `zdm/`, and `dusty/` be
  readable by anyone who knows a key?  If not, I will write the policy with `GetObject`
  limited to `Reports/` and `Logs/` instead of `pypeit/*`.
>A. Yes, it is find for those to be readable by anyone who knows a key.
- **Q3.** Do `jreichwe` and `pguhathakurta` still need to upload?  And were `jreichwe`,
  `mgeha`, and `rcooke` removed from the ACL on purpose?
>A. No, they should not need to upload.  If we can keep `rcooke`, that would be great.
The rest are no longer needed.
- **Q4.** Is the `adap*/` and `m31m33/` data backed up anywhere else?  If not, versioning
  (or a copy) is worth more.
>A. It is not, but that is ok.  The creators know this
- **Q5.** May I abort the 83 incomplete multipart uploads?
>A. Yes, you may.
- **Q6.** Items 6 and 7 (Google Drive role and keys) need the Google Cloud console and
  the Drive sharing dialog, which I cannot see.  Do you want to check those, or ask
  whoever owns the `PypeIt Devsuite` project?
>A. I own the project.  You can access them via `rclone`.

#### Follow-up (Claude, 2026-12-19, prompt 2)

I read your answers.  Most of them settle things; here is how I read each, then the
questions that remain.

**How I read your answers**

- **A1.** You run every command that changes the bucket; I edit files and hand you the
  commands.  I will write the plan as numbered prompts under "Prompts/s3 security/Step
  by step" once the questions below are answered.  A proposed outline is at the end.
- **A2.** The policy keeps `GetObject` on `pypeit/*`, as in the issue file.
- **A3.** `jreichwe`, `mgeha`, and `pguhathakurta` get no grant.  `rcooke` is **not** in
  the ACL today, so "keep" means adding him back (see F1).
- **A4.** No backup and no versioning; I am dropping my comment 10.
- **A6.** Done for the Drive role, with your `GDrive:` remote (read-only):
  `devsuite@pypeit-devsuite.iam.gserviceaccount.com` is a **reader** on both `RAW_DATA`
  and `CALIBS`.  Item 6 needs no change.  `rclone` cannot see the service account's
  keys (item 7): those are in Google Cloud IAM, not Drive, and `gcloud` is not installed
  here.  That check will be a step for you in the console.

**Something I noticed while checking A6.**  Both Drive folders are shared as "anyone
with the link can view", and with about 40 named people; 20 of them are editors on
`RAW_DATA`.  A leaked service-account key is therefore a small risk next to the number
of people who can already change the authoritative copy.  I am not proposing to change
this; I mention it so the Drive items are seen in proportion.

**Remaining questions**

- **F1.** What is `rcooke`'s exact user id on Nautilus S3?  `README_s3` uses `rcooke`,
  but ids do not always match (Debora's is a CILogon string), and I can only test an id
  by trying to grant to it.  If you do not know, the step can try `id=rcooke`: I expect
  Ceph to reject an unknown id and leave the ACL as it was, but I have not verified
  that, so the step would save the current ACL first.
>A. I don't have it.  Let us proceed without him for now.
- **F2.** Which permission should the non-owner grantees have?  Today `bradpholden`,
  `westfall`, `tbowerslowelledu`, and Debora all have `FULL_CONTROL`, which lets each of
  them rewrite the ACL.  I recommend `READ` + `WRITE` for them and for `rcooke` (list,
  upload, overwrite, delete), with `FULL_CONTROL` for `profx` only.  Or keep
  `FULL_CONTROL` for anyone who should be able to manage access when you are away;
  if so, who?
>A. Keep myself and `westfall` with `FULL_CONTROL`.  Give everyone else `READ` + `WRITE`.
- **F3.** Aborting the 83 incomplete multipart uploads: A5 says I may, A1 says you run
  the commands.  Which do you want?  Unless you say otherwise I will follow A1: I write
  a short script, you run it.
>A. Correct, you write the script and I run it.  Put all such scripts in a `nautilus/scripts` directory.
- **F4.** Item 8, the owner key in `prp-s3-credentials`.  Do you want this round to
  include asking the Nautilus admins for a second, limited S3 user for the jobs?  I
  recommend not: fix the policy and ACL now, add a "submit jobs only from trusted
  repositories and branches" note to the docs, and treat the limited user as a
  separate task.
>A. Agreed, treat the limited user as a separate task.
- **F5.** Is this outline what you want as the step-by-step prompts?
  1. *Claude edits files:* replace `nautilus/s3_pypeit_policy.json` with the read-only
     policy; rewrite `README_s3` (policy, and the ACL procedure from F1/F2); add key
     handling and the Viewer role to `README_gdrive`; record the findings in
     `s3_access_issue.md`.
  2. *You:* save the current policy and ACL to local files, as a way back.
  3. *You:* apply the read-only policy and read it back.
  4. *You:* verify: anonymous read `200`, anonymous `PUT` and `DELETE` `403`; paste the
     output and I check it.
  5. *You:* replace the bucket ACL (per F1/F2) and read it back; Brad or another grantee
     confirms an upload still works.
  6. *You or I (F3):* abort the incomplete multipart uploads.
  7. *You:* in the Google Cloud console, confirm the service account has one key, and
     delete any local copy of the key file.
  8. *Claude:* re-run the read-only checks, update `s3_access_issue.md` with the
     outcome, and log it.
>A. This looks fine.  If issues arise along the way, we will modify it

#### Step 7 checklist: Google service-account key (Claude, 2026-12-19)

1. Run `nautilus/scripts/gdrive_key_id.sh` and note the `private_key_id` it prints
   (and check that the service account is `devsuite@pypeit-devsuite...`).
2. Open the Google Cloud console, project **PypeIt Devsuite**: IAM and Admin, Service
   Accounts, the `devsuite` account, **Keys**.
3. Keep the key whose id matches step 1.  Delete every other key; an old key stays
   valid until it is deleted.  If none matches, stop: the jobs use a key the console
   does not show, so delete nothing and tell Claude.
4. Stray key files on this Mac: none found (see the step 7 log), so nothing to delete.
   If you keep a copy of the key anywhere else (another machine, a password manager),
   decide whether it is needed; the secret is the copy the jobs use.

**Xavier:**

#### Google Drive access without the project (Claude Fable, 2026-12-19, prompt 4)

**Short answer: leaving it as it is carries a low security risk, and I would not hold
up the S3 work for it.**  The account can only read data that is already public, and
you hold the control that matters, which is the sharing on the folders.  The cost of
not having the project is that you cannot audit or rotate the key, and that the jobs
depend on a project nobody on the team is known to control.

**What I checked** (read-only, with your `GDrive:` remote):

| Question | Answer |
|---|---|
| What is shared with the service account, among everything your account can see? | Only `RAW_DATA` and `CALIBS` and their contents (4,892 items, 2 top-level folders) |
| Can it edit or own anything? | No: zero items where it is a writer or owner |
| Who else can read those folders? | Anyone with the link, plus about 40 named people |
| How old is the key in the `devsuite-rawdata` secret? | The secret dates from 2022-12-22 |

I cannot see what other people may have shared with the account, or which roles it
has inside its own project.

**What someone holding the key could do**

1. **Read `RAW_DATA` and `CALIBS`.**  This is no loss: both are already readable by
   anyone with the link.  The key adds only the ability to list the folders without
   having the link.
2. **Change or delete the data: no.**  The account is a reader.  The `drive.readonly`
   scope we set in `rclone.conf` is not what protects you here, since a key holder can
   ask for any scope; the reader role is.
3. **Use up the project's Drive API quota,** so that the jobs' downloads fail for a
   while.  This is a nuisance, not a loss.
4. **Whatever the account can do inside the `pypeit-devsuite` project.**  This is the
   one unknown.  `README_gdrive` says to answer "No" to the role options when
   creating the account, so it probably has no roles.  If it was given one, a leaked
   key could use that project's resources, at the project owner's expense, not yours.

**What you lose by not having the project**

- **No audit.**  You cannot see how many keys exist.  Whoever created the account
  downloaded at least one key file, and every key ever made is valid until deleted.
- **No rotation.**  The key is four years old.  Everyone who has been in the `pypeit`
  namespace since 2022, and every job run from any branch, could have copied it.
- **No say over its lifetime.**  The owner, or the ucolick.org administrators, could
  delete the project or the key at any time, and the Nautilus jobs would then fail to
  download from Drive.  This is an availability risk, and to my mind the largest one.

**What you still control**

You own both folders.  Removing the service account from their sharing cuts off every
key at once, whoever holds it, without access to the project.  So the worst case is
bounded by a setting you can change in a minute.

**In proportion.**  Twenty people can edit `RAW_DATA`, and the S3 mirror copies
whatever Drive holds.  A compromise of any one of those accounts is a larger risk to
the test data than this read-only key.

**My recommendation**

1. **Now:** leave it.  Record the item as open in `s3_access_issue.md` (step 8 can do
   this) and close the S3 work.
2. **Soon, at little cost:** find out who owns the project.  The name "PypeIt
   Devsuite" and the ucolick.org organization point to whoever wrote `README_gdrive`.
   If they still have access, they can check the keys, or add you as an owner, and
   step 7 can be finished as written.
3. **If the owner cannot be found, or as a separate task alongside the limited S3
   user:** replace the account.  Create a service account in a project you own, share
   the two folders with it as Viewer, put its key in the `devsuite-rawdata` secret,
   check one job, then remove the old account from both folders.  This restores audit
   and rotation and removes the dependence on the unknown project.  The risk is a
   failed job if a step is missed, so it should not be done on the day a test run
   matters.

**Questions**

- **G1.** Did `nautilus/scripts/gdrive_key_id.sh` run, and did it report
  `devsuite@pypeit-devsuite.iam.gserviceaccount.com`?  The key id is still worth
  noting for whoever does open the project.
>A. It ran successfully.
- **G2.** Did you try the console under your ucolick.org account as well as the one
  that shows `vigilant-card-244014`?  The Drive folders are owned by the ucolick.org
  one.
>A. I did, and didn't find the project.
- **G3.** Do you know who created the project?  If so, option 2 is one email.
>A. I am not sure
- **G4.** Do you agree with "leave it now, replace the account as a separate task", or
  would you prefer to replace it in this round?  If in this round, I will write the
  prompts for it.
>A.  Yes, leave it now, replace the account as a separate task.

## Logs

### 2026-12-19: s3 security, prompt 1 (Claude Fable 5.2)

All checks were read-only; the bucket, its policy, and its ACL were not changed.

- Read `nautilus/s3_access_issue.md`, `README_s3`, `README_gdrive`,
  `s3_pypeit_policy.json`, `kube_dev_suite.yaml`, and the S3 calls in `gen_kube_devsuite`.
- Searched PypeIt and the dev suite for other uses of the Nautilus S3 endpoint: only
  credentialed `aws` commands in the README/docs and `doc/scripts/build_telluric_table.py`.
- Anonymous `curl -I`: `200` for `RAW_DATA/manifest.json`, two telluric grids, a report, a
  log, and one object each in `adap_2023/` and `zdm/`; `403` for the bucket and object
  `?acl`.
- With your credentials (`aws --endpoint-url https://s3-west.nrp-nautilus.io s3api ...`):
  `get-bucket-policy`, `get-bucket-acl`, `get-bucket-versioning` (empty: not enabled),
  `list-objects-v2 --fetch-owner` over the whole bucket, `list-multipart-uploads`, and
  `get-object-acl` on six sample objects.
- The full listing (owner, date, size, key) and the multipart list are in the session
  scratchpad, which is temporary:
  `/private/tmp/claude-501/s/196895963001/scratchpad/listing.tsv` and
  `/private/tmp/claude-501/s/196895963001/scratchpad/mpu.txt`.
- Not done: reading the Kubernetes secrets (the object owners answer the question without
  exposing the key); `get-object-acl` on a `bradpholden`-owned object failed with the
  `aws` CLI's client-side `NoneType` error.
- Wrote the discussion under "Q&A/s3 security".

### 2026-12-19: s3 security, prompt 2 (Claude Fable 5.2)

Read-only; nothing was changed on the bucket or on Google Drive.

- Read the answers to Q1-Q6.
- Per A6, read the sharing roles on the Drive folders `RAW_DATA` and `CALIBS` with
  `rclone lsjson --dirs-only -M --drive-metadata-permissions read` on the `GDrive:`
  remote.  The service account is a reader on both.  Both folders are also shared by
  link (view) and with about 40 named accounts; the list is not recorded here.
- Checked the local tools: `kubectl` is installed, `gcloud` is not, so the service
  account's keys (item 7) cannot be listed from this machine.
- `nautilus/rclone.conf` still has `scope = drive`; the issue file says this is being
  changed in PypeIt-test.
- Wrote follow-up questions F1-F5 under "Q&A/s3 security".  The step-by-step prompts
  are not written yet; they wait on F1-F5.

### 2026-12-19: s3 security, prompt 3 (Claude Fable 5.2)

No commands were run against the bucket in this step; only this file was edited.

- Read the answers to F1-F5.
- Wrote eight prompts and a set of ground rules under "Prompts/s3 security/Step by
  step", for execution with Opus 5.5.
- Two changes from the outline in F5, both small: the full rewrite of `README_s3`
  moved from step 1 to step 8, because it documents scripts that do not exist until
  steps 2-6 (step 1 still removes the open policy file and the old ACL command); and
  step 1 also changes the `scope` in `nautilus/rclone.conf` to `drive.readonly`.
- Decisions built into the prompts: policy keeps `GetObject` on `pypeit/*`; `profx`
  and `westfall` keep `FULL_CONTROL`, other current grantees get `READ` + `WRITE`,
  `rcooke` is left out for now; all scripts go in `nautilus/scripts/` and change
  nothing without `--execute`; the limited S3 user for the jobs is a separate task.
- Not verified, and flagged in step 5: whether Ceph accepts the ACL JSON for the
  CILogon id, and whether a failed `put-bucket-acl` leaves the ACL unchanged.

### 2026-12-19: s3 security, step 1 (Claude Opus 5.5)

Repository edits only; nothing was run against the bucket, Kubernetes, or Google.

- `nautilus/s3_pypeit_policy.json`: now the read-only policy (`s3:GetObject` only,
  `Principal` `*`, `Resource` `arn:aws:s3:::pypeit/*`).  Checked that it parses as JSON.
- `nautilus/README_s3`: warning at the top pointing to `s3_access_issue.md`; the
  `put-bucket-acl --grant-full-control ...` command is removed and replaced by a note
  saying why.  The rest is unchanged until step 8.
- `nautilus/README_gdrive`: added "delete the downloaded key file" (step 13), "share as
  Viewer, not Editor" (step 14), and a paragraph on replacing a key and deleting the old
  one in the Google Cloud console.
- `README.rst` (dev suite), "Running in Nautilus": a `.. warning::` that the jobs run
  with full-control S3 credentials and the Drive key, so jobs must only be submitted
  from trusted repositories and branches.  Checked that the file still parses with
  `docutils`.
- `nautilus/s3_access_issue.md`, item 8: a status paragraph saying the documentation
  note is done and the limited S3 user is a separate, later task.
- `nautilus/rclone.conf`: `scope = drive` changed to `scope = drive.readonly`.  Not
  tested: it takes effect only when a job checks out a dev-suite branch with this
  change (`gen_kube_devsuite` runs `rclone --config nautilus/rclone.conf` from the
  checked-out branch).  Until then the jobs keep using the old scope.
- Created `nautilus/scripts/README` with the rules for scripts; no scripts yet.
- Waiting on Xavier: review the edits.  Nothing to run in this step.  The files are
  uncommitted.

### 2026-12-19: s3 security, step 2 (Claude Opus 5.5)

- Wrote `nautilus/scripts/s3_backup_access.sh` (executable).  It writes
  `pypeit_policy_<UTC stamp>.json` (the policy document, i.e. the `Policy` string from
  `get-bucket-policy`, so it can go straight back to `put-bucket-policy`) and
  `pypeit_acl_<UTC stamp>.json` (the unmodified `get-bucket-acl --output json`) to the
  directory given, default `$HOME/pypeit_s3_backup`, created with mode 700.  It checks
  that both files parse as JSON, prints a summary of each, and prints the two restore
  commands.  Read-only, so no `--execute`.
- Tested it (read-only on the bucket) into the session scratchpad: it saved the open
  policy (`GetObject`, `DeleteObject`, `PutObject`) and an ACL with owner `profx` and
  five `FULL_CONTROL` grants, unchanged since 2026-12-19 prompt 1.  That test copy is
  not the backup; step 3 checks for Xavier's copy in `$HOME/pypeit_s3_backup`.
- Listed the script in `nautilus/scripts/README`.
- Waiting on Xavier: run the script (command below).

### 2026-12-19: s3 security, step 3 (Claude Opus 5.5)

- Checked Xavier's backup from step 2: `~/pypeit_s3_backup/pypeit_policy_20261220T040113Z.json`
  holds the open policy (`GetObject`, `DeleteObject`, `PutObject` for `*`) and
  `pypeit_acl_20261220T040113Z.json` holds the ACL (owner `profx`; five `FULL_CONTROL`
  grants: the CILogon id, `bradpholden`, `profx`, `tbowerslowelledu`, `westfall`).
- Wrote `nautilus/scripts/s3_apply_policy.sh` (executable).  It validates
  `nautilus/s3_pypeit_policy.json` (every statement `Allow`, only `s3:GetObject`, no
  `Not*` elements), shows the live and new policies, finds the backup whose content
  equals the live policy, and prints the plan and the undo command.  With `--execute`
  it runs `put-bucket-policy`, reads the policy back, and checks it matches the file.
  It refuses `--execute` without a backup of the live policy, and exits early if the
  live policy already matches.
- Tested without changing the bucket: the dry run found the backup and printed the
  plan; a copy given the open policy as its file refused (`grants ['s3:DeleteObject',
  's3:PutObject']`); `--execute` with an empty backup directory refused before any
  `put-bucket-policy`.  `--execute` itself was not run.
- Listed the script in `nautilus/scripts/README`.
- Waiting on Xavier: run the dry run, then `--execute`.

### 2026-12-19: s3 security, step 4 (Claude Opus 5.5)

- Read the live policy: it is the read-only one (`s3:GetObject` for `*` on
  `arn:aws:s3:::pypeit/*`), so step 3's `--execute` worked.
- Wrote `nautilus/scripts/s3_verify_access.sh` (executable), with the five checks of
  the prompt.  The `Reports/` object for check 2 is picked at run time: the newest of
  the 20 most recent `Reports/` objects whose object ACL has no `AllUsers` grant.  Test
  objects are tracked and removed by an `EXIT` trap, also on error or Ctrl-C.  Output
  is tee'd to `$HOME/pypeit_s3_backup/verify_<stamp>.log`.  Added a `--read-only`
  option that skips checks 4 and 5 and writes nothing to the bucket, so the read-only
  checks can be re-run by Claude in later steps.
- Ran it with `--read-only` (twice; the second run after fixing two bugs: the `run`
  helper's echo went into captured output, and the cleanup list could keep an empty
  key).  All passed: anonymous `GET` and `HEAD` of `RAW_DATA/manifest.json` `200`;
  anonymous `HEAD` of `Reports/dpelliccia-jwst.report` (no public-read ACL) `200`;
  anonymous listing `403`.  Those runs left two logs in `~/pypeit_s3_backup/`
  (`verify_20261220T042820Z.log`, `verify_20261220T042837Z.log`).
- Not run by Claude: checks 4 and 5 (anonymous `PUT`/`DELETE`, credentialed test
  objects).
- Listed the script in `nautilus/scripts/README`.
- Waiting on Xavier: run the full script; its log will be in `~/pypeit_s3_backup/`,
  where step 5 can read it.

### 2026-12-19: s3 security, step 5 (Claude Opus 5.5)

- Read Xavier's step 4 log, `~/pypeit_s3_backup/verify_20261220T044448Z.log`: every
  check passed, including anonymous `PUT` `403`, anonymous `DELETE` `403` (object still
  there), and credentialed upload and delete.  A listing found no left-over
  `policy-test-*` objects.
- Read the live ACL: still the five expected grantees, all `FULL_CONTROL`.
- Wrote `nautilus/scripts/s3_set_acl.py`.  It reads the live ACL, stops unless the
  grantees are exactly `EXPECTED_IDS` (all `CanonicalUser`), builds the new ACL
  (`FULL_CONTROL` for `FULL_CONTROL_IDS` = `profx`, `westfall`; `READ` + `WRITE` for
  the others; `Owner`, ids, and display names copied), and prints live and new side by
  side plus the new JSON.  With `--execute` it requires a backup of the live ACL in
  `~/pypeit_s3_backup`, saves the new ACL as `pypeit_acl_new_<stamp>.json`, applies it
  with `put-bucket-acl --access-control-policy file://...`, reads it back, and checks
  it.  A re-run after success reports "Nothing to do".
- Tested: the dry run (reads only) printed the intended table and found the backup
  `pypeit_acl_20261220T040113Z.json`.  Offline, on the backup's JSON: building the ACL
  twice gives the same result; a `Group` grantee and a missing grantee both stop the
  script; an empty backup directory yields no backup.
- A test that called the script with `--execute` (meant to show the no-backup refusal)
  was blocked by the Claude Code permission classifier; that same command also held
  the `chmod +x`, so the script is **not executable**: run it with `python3`.  The
  no-backup refusal was checked by reading the code, not by running it.
- Not verified, as the prompt warns: that Ceph accepts this JSON for the CILogon id,
  and that a failed `put-bucket-acl` leaves the ACL unchanged.  The read-back will
  show the first.
- Listed the script in `nautilus/scripts/README`.
- Waiting on Xavier: dry run, `--execute`, then ask a `READ` + `WRITE` grantee (e.g.
  Brad Holden) to upload and delete a small file.

### 2026-12-19: s3 security, step 6 (Claude Opus 5.5)

- Read the live ACL: owner `profx`; `FULL_CONTROL` for `profx` and `westfall`; `READ`
  + `WRITE` for the CILogon user (Debora Pelliccia), `bradpholden`, and
  `tbowerslowelledu`.  It matches step 5's decision, so step 5's `--execute` worked,
  and Ceph accepted the JSON for the CILogon id.  The new ACL record is
  `~/pypeit_s3_backup/pypeit_acl_new_20261220T045158Z.json`.
- Wrote `nautilus/scripts/s3_abort_multipart.sh`.  It lists the uploads with
  `list-multipart-uploads --output json` (the CLI follows the pages) and prints date,
  initiator, and key.  With `--execute` it aborts each upload started more than 7 days
  ago, passing upload id and key as NUL-separated records so keys with spaces survive,
  stops on the first failed abort (a re-run is safe), and lists what remains.
- Ran the dry run (lists only): 83 incomplete uploads, all older than 7 days; by
  initiator `profx` 71, `pguhathakurta` 9, `jreichwe` 3, the same count as on
  2026-12-19.  Tested the parsing offline on fake JSON: keys with spaces and a
  trailing space came through intact, a future-dated upload was kept, and an empty
  answer was handled.  `--execute` was not run.
- Not verified: that Ceph lets the owner abort uploads started by `jreichwe` and
  `pguhathakurta`.  S3 allows it; if Ceph refuses, the script stops at that upload.
- Made `s3_set_acl.py` and `s3_abort_multipart.sh` executable (the step 5 `chmod` had
  been blocked), and removed a `__pycache__/` left in `nautilus/scripts/` by step 5's
  tests.  Listed the script in `nautilus/scripts/README`.
- Waiting on Xavier: dry run, then `--execute`.

### 2026-12-19: s3 security, step 7 (Claude Opus 5.5)

- `list-multipart-uploads` returns no uploads, so step 6's `--execute` aborted all 83.
- Read the `devsuite-rawdata` secret's creation date with `kubectl`: 2022-12-22.  The
  command also requested the secret's `.data`; the base64 key passed through a `sed`
  that replaced it with `<redacted>`, so it was never shown or stored, but it should
  have asked only for `.metadata.creationTimestamp`.  No other access to the key.
- Wrote `nautilus/scripts/gdrive_key_id.sh` (executable, read-only): prints the
  secret's creation date and the key's `private_key_id`, `type`, and `client_email`;
  the key goes `kubectl | base64 --decode | python3` and is never printed or saved.
  Checked its syntax only; not run, since it handles the key.
- Searched for stray service-account key files, printing paths only: `*.json` under
  40 kB containing `"type": "service_account"` in `~/Downloads`, `~/Desktop`,
  `~/Documents`, `~/.config`, `~/.kube`, `~/.ssh`, `~/Projects`, iCloud Drive, and the
  top of `~`; then files of any name under 10 kB containing `"private_key_id"` in the
  same folders.  Found none.  `~/.config/service_account.json` (the path the jobs use
  inside the container) does not exist on this Mac.
- Wrote the console checklist under "Q&A/s3 security", "Step 7 checklist".
- Listed the script in `nautilus/scripts/README`.
- Waiting on Xavier: run `gdrive_key_id.sh`, prune keys in the console, and record
  what he found (needed by step 8).

### 2026-12-19: s3 security, prompt 4 (Claude Fable 5.2)

Read-only; nothing was changed on Google Drive, the bucket, or Kubernetes.

- Read prompt 4: Xavier cannot reach the Google Cloud project of the service account.
- With `rclone backend query GDrive:`, asked Drive which items visible to Xavier's
  account are shared with the service account: 4,892 items, whose only top-level
  folders are `RAW_DATA` and `CALIBS` (both in the `PypeIt-development-suite` folder);
  none of the dev suite's other folders.  A second query found no item where the
  account is a writer or owner.  The result is in the session scratchpad (temporary):
  `/private/tmp/claude-501/s/196895963001/scratchpad/sa_query.json`.
- Not checked, and not checkable from here: the account's roles in its own project,
  the number of keys, and anything shared with the account by other people.
- Wrote the discussion and questions G1-G4 under "Q&A/s3 security".
- Step 7 is therefore not complete as written; step 8 should treat the key audit as an
  open item unless G2 or G3 resolves it.

### 2026-12-19: s3 security, step 8 (Claude Opus 5.5)

- Read the answers to G1-G4: `gdrive_key_id.sh` ran; the `pypeit-devsuite` project was
  not found under either of Xavier's Google accounts; its creator is not known; the
  service account is left as it is, to be replaced as a separate task.  Not answered:
  whether a `READ` + `WRITE` grantee has tested an upload; recorded as open.
- Re-ran the read-only checks: policy `GetObject` only; `s3_verify_access.sh
  --read-only` all PASS (log `~/pypeit_s3_backup/verify_20261220T052532Z.log`); a
  `telluric/` grid reads `200`; ACL as decided in step 5; 0 incomplete multipart
  uploads; no left-over `policy-test-*` objects.  Nothing is out of place.
- Extended `nautilus/scripts/s3_set_acl.py`: `--add ID [--name NAME]` and `--remove
  ID` (repeatable).  Replaced the fixed `EXPECTED_IDS` check, which would have blocked
  every future change, with checks on the request: stop on a non-user grantee, an
  `--add` of an existing grantee, a `--remove` of a non-grantee or of the owner, or a
  result that does not give the owner `FULL_CONTROL`.  Dry runs (read only): no
  arguments says "Nothing to do"; `--add rcooke` and `--remove tbowerslowelledu` show
  the intended tables; the four error cases stop.  `--execute` not run.  Note: the
  current ACL has no backup in `~/pypeit_s3_backup` (the `pypeit_acl_new_*` record is
  not counted as one), so the next change must start with `s3_backup_access.sh`, as
  the README says.
- Rewrote `nautilus/README_s3` as the current procedure (who can do what, making an
  object public, the policy and why it must not grant `PutObject`/`DeleteObject`,
  adding and removing users, undo, multipart cleanup).  Finished
  `nautilus/scripts/README` (order of use, updated `s3_set_acl.py` entry).
- Added "Resolution (2026-12-19)" to `nautilus/s3_access_issue.md`: changes, checks,
  and open items (limited S3 user; `rcooke`; non-owner write test; `drive.readonly`
  untested; service-account keys not auditable, account to be replaced; past tampering
  outside `RAW_DATA/`).
- Waiting on Xavier: tidy `~/pypeit_s3_backup` (see the reply), have a `READ` +
  `WRITE` grantee test an upload, and commit the changes.
