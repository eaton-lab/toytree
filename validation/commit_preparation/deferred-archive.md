# Deferred validation archive — 2026-11-11

The review assigned all 2,486 deferred files a disposition. This follow-up
archives 2,206 historical outputs and source snapshots, retains 15 evidence
files in Git, and leaves 265 files deferred: 261 paused-study files, three
notebooks, and `TODO.txt`. The notebooks and TODO retain their existing edits.
The approved `final_pass/primary/audit.json` is one of the 15 evidence files;
its contents, like all other files in the paused study, are unchanged.

The archive is outside the checkout at:

```
/home/deren/Documents/tools/toytree-recovery/2026-11-11-deferred-archive/
```

It contains `historical-validation.tar.gz`, `manifest.json`, and verification
receipts. [The repository ledger](deferred-archive.json) records every archived,
retained-evidence, and still-deferred path with its size and SHA256. It also
records the archive and external manifest checksums. The original complete
recovery snapshot and earlier commit-preparation records remain unchanged.

## Verification and removal

All work ran serially. Archive creation streamed file contents with a 512 MiB
process memory limit; measured peak resident memory was about 21 MiB. Each of
the 2,206 archive members was read back and verified against the source size
and SHA256. The compressed archive checksum was then checked again, and local
source checksums were rechecked before removing the untracked copies. No
directories were removed.

The archive contains 157,251,621 uncompressed bytes in 45,619,411 compressed
bytes. Its SHA256 is:

```
dc53b15f7275d4b1e5e0d80195a6fee20522fd9732ac6dd2a14bf8205f9f1e99
```

After removal, all 15 evidence files and all 347 protected files still matched
their original hashes. The protected check includes the paused study's
existing tracked files and ignored caches, in addition to the 265 deferred
files. The JSON, JSONL, TSV, and text evidence was checked for readability;
historical contents, including failure records and raw R output, were retained
without normalization. No scientific results or performance claims were
recomputed in this housekeeping step.

## Ignore policy

The new rules cover generated validation logs, profiler traces, posterior
draws, named per-run outputs, and exact reviewed historical output paths. They
do not blanket-ignore JSON, TSV, or ZIP files. The paused `final_pass` study and
curated `fixtures` and `references` directories are explicitly exempted from
these new rules. Existing cache rules remain unchanged.

The rules were checked against tracked paths, protected files, the retained
evidence, and representative future evidence paths. No additional protected
or tracked paths became ignored. All 2,159 archived generated-output paths
are covered; the 47 archived source ZIPs remain visible if restored. Archives
retain these snapshots as provenance rather than treating them as disposable
build products.

## Recovery

First compare this command's output with the archive SHA256 above:

```sh
sha256sum /home/deren/Documents/tools/toytree-recovery/2026-11-11-deferred-archive/historical-validation.tar.gz
```

Restore into a new, separate directory so that current checkout files are not
overwritten. Replace `/path/to/new-restore-directory` with an unused location:

```sh
mkdir /path/to/new-restore-directory
tar -xzf /home/deren/Documents/tools/toytree-recovery/2026-11-11-deferred-archive/historical-validation.tar.gz -C /path/to/new-restore-directory
```

Members retain their checkout-relative paths under `validation/`. Individual
restored files can be checked against `archive_files` in the repository ledger
or `files` in the external `manifest.json` before copying selected files back.
Historical scripts that consumed archived raw outputs will need those inputs
restored. Their absence does not change the retained source, fixtures, or
previous validation evidence.
