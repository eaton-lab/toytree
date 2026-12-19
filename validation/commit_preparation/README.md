# Accumulated development commit series

This record covers preparation of the dependency-ordered development series on
`fix/pcm-inference-hardening`, starting at `26be26c6`. It records the state tested
for committing; it is not a release announcement or a performance claim.

## Recovery and file ownership

Before changing the index, a complete snapshot of tracked content and nonignored
untracked files was saved outside the checkout at:

```
/home/deren/Documents/tools/toytree-recovery/2026-11-11-commit-prep
```

The archive includes the original working files, including deferred research
outputs. Adjacent records preserve HEAD, branch, index, both tracked patches,
status, environment, and SHA-256 checksums. Archive contents were checked against
the file inventory. The persistent copy, rather than `/tmp`, is the recovery
source.

`manifest.json` assigns every initial pending file, plus integration corrections,
to a group or an explicit deferral. Original size/checksum fields describe the
initial review state; reviewed fields describe the final staged content.
`stage-audit.json` records intermediate shared-file contents. `commits.json`
records the actual first thirteen commits and their changed paths, including
prerequisite caller corrections. The final integration commit contains this
record and is identified by Git itself to avoid a self-referential hash.

Shared files were staged selectively: ToyTree and MultiTree interfaces, package
exports and the PCM registry, dependency declarations, mixed tests, fixtures,
navigation, README, and the changelog. Implementations and exports were introduced
together. Private-import migrations were included with their owning package
moves; forwarding aliases were not introduced. The two cleanup test modules now
have distinct drawing and PCM names, without changing pytest import policy.

All 6,880 original pending paths are accounted for. The 2,486 deferred files
were checked against the recovery inventory and remain byte-identical.

Raw per-run benchmark logs, profiles and posterior draws remain outside the
commits. Reproducible runners, concise reports, reference fixtures, provenance,
and frozen sources required by retained tests are committed. Archived evidence
listed in `preserved-whitespace.json` is byte-identical to the recovery snapshot;
its historical whitespace was not rewritten. Active production code and tests
pass the staged whitespace check.

Personal `TODO.txt` edits, the working `docs/pgls.ipynb`, and the canonical-directory
`consensus2.ipynb` and `infer-alien-tree.ipynb` drafts remain unstaged. Retained
alien-tree implementation code stays experimental. Existing tracked drafts and
historical artifacts were not deleted merely because they are unfinished or
large.

## Commit order and validation

Every group was exported from the index to a clean source directory before its
focused checks. Tests could not import unstaged implementations from the working
checkout. Clean wheel builds removed previous build output and used isolated
installation targets at package-migration boundaries.

| Group | Scope | Final focused result |
| --- | --- | --- |
| 1 | Core copying and structural refresh | 56 passed |
| 2 | Metadata, I/O, pandas and Alignment | 599 passed; wheel imports and I/O |
| 3 | Modification, rooting and distances | 1,283 passed; one source-export Git-index skip checked separately |
| 4 | Random-tree simulation | 111 passed |
| 5 | PCM organization and corrections | 159 passed; wheel/public registry and VCV smoke |
| 6 | PCM regression extensions | 92 passed, 33 optional-backend skips; curated-evidence recheck 27 passed, 2 skips |
| 7 | Inference, sequence simulation and support | 435 passed; wheel and installed fallback workflows |
| 8 | Optional RAxML-NG adapter | 27 passed, including the installed executable |
| 9 | Drawing, annotation and mappings | 325 passed; installed SVG/annotation/MultiTree checks |
| 10 | Network parsing | 72 passed |
| 11 | MultiTree ownership and operations | 243 passed |
| 12 | CLI and terminal output | 2,605 passed, 3 documented skips; wheel and installed text pipeline |
| 13 | Public tutorials and navigation | 13 executable guide checks; 169-page build and local-link audit |
| 14 | Guidance and integration record | 17 focused checks; final wheel/build and `integration.json` |

`results.json` retains commit descriptions and the focused pytest summaries.
Counts overlap across groups and should not be added as independent tests.
Additional broad drawing checks passed 1,555 cases; nine CLI-dependent cases
were reserved until the CLI group and then passed there. A superseded early PCM
export completed with 1,684 passes, six skips and one forward-dependency failure
in VCV; the group-5 candidate was corrected to use the available joining API, and group 7 migrated it with the new API.

## Final integration

The complete default selection has 11,061 cases: 11,015 passed and 46 were
skipped for documented reasons across the retained run and continuation. The
continuation passed all 464 requested cases, including the overlap and corrected
fixture. Two additional modules were skipped during collection. There are no
unresolved test failures. The existing default exclusion of
212 `threshold_research` cases is deliberate: these are retained archived
algorithms and experiment replays, rather than validated default functionality.
The selection itself is tested. The alien-tree research module is explicitly
skipped pending redesign. Pyro and PyTorch were unavailable in this environment;
their runtime-dependent checks were skipped, with reference evidence preserved.
Available NumPy and Numba paths were exercised. Installed inference workflows
also passed with imports of Numba, Torch and Pyro blocked.

An early complete-suite attempt was interrupted and is not included in coverage.
The restarted run reported 10,599 cases before its tool session disappeared and
the process stopped without a final summary. Its retained per-case reports were
matched to the unchanged ordered collection. A fresh candidate run continued
from the last reported case, repeating that boundary case to cover any interrupted
teardown, and included the corrected fixture regression. `integration.json`
records the unique coverage counts and hashes; the persistent evidence retains
all collected IDs, prefix results, continuation IDs, and final outcomes. This
covers the complete default selection without claiming a single uninterrupted run.

The multistart regression found that
`validation/sequence_search/reliability.jsonl` had been classified as raw output.
It is a required reference fixture, so it was restored to the committed inventory.
Its targeted rerun and the final continuation pass with the fixture present.
Skipped selected cases were rerun separately to capture their reasons after the
interruption.

The default suite covers model ownership, seeded inference, FBP/TBE and rooting,
JSON contents, alignment/simulation, metadata round trips and available checkpoint
paths. A Git-index artifact-size check was run in the real repository because a
source export has no Git index. An opt-in CLI timing check also required exact
metadata equality through two rootings and unrooting at 100 and 500 tips.

See `performance.json` for before/after warmed measurements and investigation of
noisy increases above 10%. Reproduce the paired protocol with
`compare_snapshots.py BEFORE AFTER OUTPUT --cpu CPU_INDEX`. No tolerances,
optimization checks, numerical references, or research-selection defaults were weakened during preparation.

## Documentation and migration

`docs-audit.json` records built links, notebook/page pairing, and existing legacy
drafts separately. All 145 changed canonical notebooks have published pages and
no saved error outputs. Nine representative notebooks were executed cell by cell
against the final source export; see `examples.json`. This included pandas,
parsing/writing, MultiTree, distance and likelihood inference, bootstrap support,
and visual mappings. The parsing example fetched its public inputs read-only.
Other saved examples retain their existing execution evidence; this pass did not
re-run every remote or optional Bayesian tutorial.

Corrections made during preparation include the removed `sequence_model` keyword
in the distance workflow, stale navigation and local links, and matching source
notebook prose. The fixed-tree likelihood guide now describes the high-level
parameter controls and replicate estimation correctly; experimental backend and
optimization-performance prose remains deferred to development records. The unreleased changelog was consolidated around current APIs,
its front matter repaired, and experimental inference-performance claims removed.
The pre-existing released history remains unchanged. The publisher now saves
successfully executed notebook output back to its canonical source.

Applications should use public package interfaces. Internal layouts and migration
maps are documented in the inference, PCM, I/O/data, drawing, and network
architecture guides and cleanup records. In particular:

- Feature ownership now comes from metadata; `edge_features` remains a view.
- High-level ML inference estimates supported parameters by default; use
  `fixed_parameters` to hold groups fixed. Low-level fitting remains explicit.
- Sequence simulation returns Alignment by default; `return_type="dict"` retains
  dictionary output. Inference JSON retains full reports and replicate trees.
- The obsolete inference CI/RI export belongs to PCM. Deprecated style imports
  and binary CLI transport are removed; Python native transport is separate.
- Structural edits may replace Node objects. Re-select nodes after an edit.

No version bump, push, tag, publication, history rewrite, or deletion of deferred
research artifacts is part of this series.
