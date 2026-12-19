# 4.0 compatibility and release preparation

This is development evidence, not a release announcement. The comparison is
against the `3.0.11` Git tag, rather than a previous development commit or main.
The candidate starts at `f339b46cbfbff89e54e682037c9eeeeaf642d557` with the release
preparation changes in the working tree. Exact baseline commit, candidate source
state and source-content hashes are in `compatibility.json`.

## Compatibility audit

The static inventory covers exported package names, public class members and
decorator-bound interfaces, including the old `toytree.style` namespace. It uses
Griffe without importing either ToyTree version. Relative-path resolution is
disabled explicitly so an exported baseline cannot accidentally resolve to the
working checkout. The regression tests include that failure mode.
Every baseline Python file is checked against the Git tag's blob hash before
comparison; an unchanged version label alone does not identify the baseline.

The comparison finds 385 baseline and 1,084 candidate names, 68 removals,
767 additions and 56 changed signatures. These counts include aliases and style
fields; they are not counts of independent functions or incompatible changes.
Both versions' selected exports resolve. All 68 removals have reviewed
dispositions in `reviewed-removals.json`. Annotation-only changes and private
implementation relocations are excluded from signature differences.

Reviewed change groups:

| Group | Interpretation |
| --- | --- |
| Style namespace, stored tree styles, annotation names and draw arguments | Intentional public break; explicit drawing and annotation replacements are documented. |
| Random-tree generators and `random_names` | New process/conditioning interfaces and label policy; use keywords and do not promise cross-version seed identity. |
| Matrix joining, consensus and network names | Public replacements exist; consensus length statistics and network parent selection also change behavior. |
| Continuous/discrete trait simulators | Replaced workflows, including one-trait Series output and explicit root distribution; not simple aliases. |
| PIC `feature` → `trait`; `state_frequencies` → root-prior control | Keyword breaks; root versus stationary distributions require semantic review. |
| RFG matching-split and mutual-split-information distances | `normalize` defaults changed from True to False. |
| MultiTree consensus feature wrapper | `conditional` defaults changed from True to False; explicit feature selection remains important. |
| Writers | Formatting defaults changed from `%.12g` to `auto`; quote and metadata preservation also changed. |
| Node masks and axes outlines | Changed argument contracts; use the new visibility/region/style controls. |
| Optional arguments added to existing calls | Mostly additive, but inserted positional arguments require migration to keywords. |
| Node support `np.nan` → `math.nan` | Equivalent NaN default, not an intended numerical change. |
| Log level default | Explicitly request INFO when needed. |

Manual review also covers scientific corrections, node ownership after structural
edits, root-stem behavior, CLI commands, metadata/serialization and checkpoint
scope. The user-facing guide is `docs/pages/migration-4.0.md`. New high-level
inference, Alignment and development-only removed aliases are distinguished from
APIs present in 3.0.11. Numerical regressions remain in the subsystem suites;
static inventories do not prove behavioral equivalence or downstream readiness.

Reproduce without switching branches, modifying the index, or importing old code:

```bash
git archive --format=tar -o /tmp/toytree-3.0.11.tar 3.0.11 toytree pyproject.toml
# Extract into a new empty source directory, e.g. /tmp/toytree-3.0.11.
python validation/release_4_0/compatibility_audit.py /tmp/toytree-3.0.11 \
  --output /tmp/toytree-compatibility.json
```

Use the docs environment (Griffe is optional). Review the report and source hash
whenever public APIs change; do not blindly overwrite the reviewed inventory.

## Release infrastructure

`.github/RELEASING.md` owns candidate checks, version/tag identity, serial resource
limits, prerelease handling and publication instructions. The version is now
`4.0.0.dev1`; it is not tagged. The old all-tag publishers and placeholder CI
are replaced with one reusable validation chain and an explicitly gated release
workflow. Prerelease docs are build artifacts; stable deployment is restricted
to an explicitly published final version.

No pushes, tags, GitHub releases, PyPI uploads, Pages deployments, repository
settings or automation changes are part of this work. `TODO.txt` and all files
in the paused `validation/fast_search/final_pass` study are protected by
before/after checksums. The Git index is left unchanged.

## Validation

Current-dependency failures found during the first hosted alpha-candidate run
and their scoped corrections are recorded in [alpha-ci-fixes.md](alpha-ci-fixes.md).

Initial preparation results are recorded in `validation.json`; the subsequent
full-suite run and fixes are recorded in [`full-suite.json`](full-suite.json).
The new
tests cover representative migration replacements, isolated historical source
resolution, tag/version/commit identity, invalid development/local tags, artifact
metadata, generated-site exclusion, serial workflow ordering and publication
gates. Wheel/sdist and docs checks use isolated output/install directories.

The initial focused run passed 99 tests. The default suite collected 11,020 selected
tests without errors (212 archived-research cases deselected); this was collection,
not a fresh full-suite execution. The local environment lacked Numba, Pyro and
CairoSVG, and the alien-tree research tests remain explicitly skipped.

An initial CLI preview check exposed equivalent SVG encodings of signed zero
and exact semicircle arcs across numerical-library versions. The saved-preview
comparison now canonicalizes those cases without a numeric tolerance. Negative
tests retain sensitivity to changed endpoints, radii, sweep direction, styles and
non-semicircular large-arc flags. Same-run figure replay still compares exactly.
No scientific algorithm, expected data or drawing implementation was changed.

### Full default suite after fixes

The final full run passed **9,891 tests**, with **1,151 skips** and the unchanged
**212 archived-research deselections**, in 23 minutes 59.94 seconds. The first
pass had 44 failures; the report assigns each to its cause and correction.
The focused correction panel passed 392 tests. Separate environments passed
20 accelerated search checks and two exact historical draw replays.

The main production fix prevents DataFrame-backed distance matrices from being
modified by normalization. On the tested NumPy 2.4/pandas 2.2 combination,
`np.array(frame, copy=True)` can share the frame's storage. Copying the converted
ndarray restores input ownership, correct distance units, and read-only input
support. The active historical-reference adapter also isolates joining inputs;
frozen source bytes and scientific tolerances remain unchanged.

Other corrections make accelerator requirements explicit in tests, remove a
source-test dependency on an installed CLI script, and isolate snapshot unit
tests from installed compiler metadata. Exact historical draw tests run in
their recorded environment, with a required sequential CI replay job; current
environments retain exact serial/parallel/checkpoint comparisons.

Jobs ran one at a time with numerical thread counts limited to one. The final
run's sampled aggregate process RSS peaked at 627.15 MiB, while available system
memory stayed above 16.59 GiB. Neither run triggered the memory guard. All 344
protected study/TODO files retained their checksums, and HEAD and the index were
unchanged. Raw logs and memory samples are outside the checkout; their hashes
and skip reasons are in the report. Earlier built distributions predate this
runtime fix and must be rebuilt before release.

Hosted Linux/macOS/Windows/Python-version matrices, CPU Bayesian checks, PyPI
Trusted Publishing and final Pages deployment have not been executed by this
local change. They remain release gates. Earlier scientific integration records
remain historical; the fresh local full-suite evidence is recorded separately.

## Local versioned documentation preview

[Versioned-docs validation](versioned-docs.md) records the preserved 3.x archive,
4.0 default preview, deployment tests, browser checks, and remaining publication
gates. It does not authorize a hosted deployment.

## Core and optional export readiness

[Core/export validation](optional-backends.md) records 3,968 passing checks and
fresh wheel/sdist installation evidence for the downstream dependency use case.
The export-only environment excludes Numba, PyTorch, and Pyro. Broad accelerator
and Bayesian execution remains distinct from this successfully tested scope.
