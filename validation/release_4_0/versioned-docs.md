# Local versioned-docs validation — 2026-12-03

Scope: build and validate a local two-version site and prepare its deployment
checks. Nothing was pushed, published, tagged, staged or committed. Remote Pages
settings, package publication and paused automations were not changed.

## Inputs and outputs

- Current source base: `cf7ea9b6f0be56bfbf19597c6c3ebc4a66009905`, plus the
  uncommitted documentation tooling changes from this review; package version
  `4.0.0.dev1`.
- Legacy source: published `gh-pages` commit
  `cbc947b6144c43999de3a3b0551459ab0c406238`, including the issue #142 hotfix.
  All 124 input files match `docs/legacy-docs-lock.json` SHA-256 values.
- Output: 617 checksummed files plus `versions.json`. Default entry point is 4.0;
  the selector labels it development documentation. The archive is labelled 3.x.
- Of the 124 archived files, 73 receive explicit HTML navigation/routing or
  sitemap changes. Other files, including theme assets, search data and the
  saved plot HTML fragment, remain byte-identical. Original inputs are unchanged.
- Local artifact: `/tmp/toytree-versioned-docs/final/toytree`; local preview:
  `http://localhost:8001/toytree/`. Temporary artifacts may need rebuilding after
  a restart; the checked-in tooling and lock contain the reproducible inputs.

## Checks performed

1. `pytest tests/docs tests/release -q`: **84 passed**, no skips (final run).
   Includes archive member/checksum validation, failed-build isolation, output
   protection, deterministic assembly, default/renamed/missing-page routing,
   removed-section bookmark fallback, JavaScript fragment/query behavior,
   prerelease labels, and disabled publication boundaries.
2. `ruff check --select F,E,I` on changed Python tooling/tests: passed.
   `git diff --check` on this task's tracked paths: passed.
3. Real 4.0 build with version-prefixed `site_url`: passed, 281 public exports and
   857 API entries. About 18 seconds wall time; `/usr/bin/time -v` reported
   401,024 KiB maximum resident set size (approximately 392 MiB). This is one
   local observation, not a performance claim or an aggregate-process memory cap.
4. Actual `fetch-legacy` command: downloaded the pinned revision and verified all
   124 files. No moving branch is used as an archive input.
5. Actual assembly and `versioned_docs.py verify`: passed. Full artifact hashes
   and legacy preservation checked. CLI docs checker: **425 links checked**,
   **0 source updates**.
6. Chromium browser checks, one session at a time: root opens 4.0; 390-pixel
   mobile pages have no horizontal overflow; version links retain shared anchors
   and clear missing ones. A root `#multivariate-k` bookmark opens the archived
   section, retaining query and fragment. Both themes render their own switcher
   and assets. Searching “Blomberg” returned five links under `4.0/` and three
   under `3.x/`, with no cross-version search results. Desktop and mobile
   screenshots inspected. Browser logs and screenshots are local validation
   artifacts under `/tmp/toytree-versioned-docs`, not package data.
7. All **344 protected files** (TODO and the paused study, including ignored
   files) match their pre-task checksums and path set. All **262 deferred status
   entries** are retained. The Git index is empty.

## Remaining deployment gates

This validates the local assembly and workflow policy, not a hosted Actions run
or a live deployment. The live site still uses branch-based Pages. Before a
future deployment, separately approve the release, configure required reviewers,
switch Pages to Actions deliberately, and enable the explicit docs publication
gate. Prerelease docs remain preview artifacts. The complete two-version artifact
is verified again before a permitted final-release upload. Preserve the pinned
legacy Git revision and deployed artifact for rollback.

The package/scientific test suite was not rerun for these documentation-only
changes. Earlier release evidence and pending hosted-platform checks retain their
existing status. See [the build and deployment guide](../../docs/VERSIONED_DOCS.md)
for repeatable commands and the exact publication boundary.

## Commit review — 2026-12-07

The December 3 results above describe the initial, uncommitted preview. The
subsequent commit review selected 15 documentation, workflow and test files.
Before staging, a recovery snapshot of those files, the original index and
protected-file checksums was saved outside the checkout at
`/home/deren/Documents/tools/toytree-recovery/2026-12-07-versioned-docs`.

Review corrected the version switcher's home links on 404 pages and tightened
legacy asset verification to cover standalone plot HTML even if an output
manifest is regenerated. Both corrections have regression tests.

Validation used a clean export of the staged index, without the working tree's
unstaged changes or caches:

- Documentation/release tests: **86 passed**, no skips.
- Full version-scoped docs build: passed; 281 exports and 857 API entries.
  Elapsed time was 18.84 seconds, with 399,440 KiB maximum resident set size
  reported by `/usr/bin/time -v`; jobs and configured thread counts remained
  serial. This measurement has the same limitations as the December 3 result.
- Assembly and checksum verification: passed for 617 files plus the manifest,
  using the pinned, verified 124-file legacy input.
- CLI documentation: **425 links checked**, no source updates.
- All **520 version-switcher destinations** in the assembled site resolve to
  existing files, including the corrected 404-page links.
- Python lint and staged whitespace checks: passed.

The earlier browser evidence remains applicable to unchanged search and ordinary
page navigation; the reviewed navigation correction was checked through its new
regression and the assembled destinations. No scientific code changed, and the
full package suite was not rerun. All 344 protected files and the 262 deferred
status entries were checked against the pre-staging snapshot. This review and
local commit do not authorize a push, publication or hosting configuration change.
