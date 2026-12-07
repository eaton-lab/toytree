# Alpha candidate: current-dependency CI corrections

The first hosted Linux full-suite run for candidate `37085d63` reported
9,915 passed, 21 failed, 1,148 skipped and 212 archived-research deselections.
Run: https://github.com/eaton-lab/toytree/actions/runs/47907186590.
The Python 3.10 focused job passed; the remaining jobs were cancelled before
retrying the corrected candidate. No alpha was published by this run.

The corrections address these failures without changing scientific tolerances:

- pandas 3 string indexes require pandas dtype predicates, rather than NumPy
  dtype conversion, in regime simulation and ancestral-state input handling.
- TimeTree age adjustments must write through the DataFrame. Updating an
  extracted Series no longer updates its parent under copy-on-write.
- Nonlinear regression display cutoffs require a writable copy of the selected
  partition bounds.
- CLI text round-trip tests compare missingness separately from present values;
  pandas can represent absent strings with either None or NaN.
- The multivariate optimizer-failure test now supplies a deterministic interior
  objective. A random dataset can instead have a boundary optimum across
  NumPy/LAPACK environments, legitimately avoiding the optimizer. The test still
  runs the real optimizer with an insufficient budget and verifies failure
  reporting and withholding of joint tests.
- The active fast-search report reader can resolve a relocated alignment beside
  its manifest and verifies the recorded SHA256 before use. The tests exercise
  relocation and checksum rejection. Historical manifests and the paused study
  remain unchanged.

Local validation ran sequentially with numerical threads limited to one:

| Environment | Focused results | Sampled peak process-tree RSS |
| --- | --- | --- |
| Python 3.12.4, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 | 286 passed, 20 skipped | 285.00 MiB |
| Python 3.12.4, NumPy 1.26.4, SciPy 1.14.0, pandas 2.2.2 | 169 passed, 16 skipped | 215.21 MiB |

The modern panel includes all `tests/otol`; the older panel includes its
TimeTree tests. Both include the affected multivariate/nonlinear regression,
PGLS ancestral-state, independent simulation-law, CLI ancestral-state, and
validation-report tests. Skips concern opt-in live OTOL requests and the absent
Pyro backend. Five threshold-mixing warnings are retained in each run.

Raw JUnit reports, commands, memory samples, and pre-edit source copies are
preserved under `toytree-recovery/2026-12-07-alpha-ci-fixes` outside the checkout.
All 344 paused-study/TODO checksums remain unchanged. Hosted platform, optional
backend, documentation and distribution checks must still pass on the corrected
candidate before publication.

## Hosted rerun and historical-replay runner

Run https://github.com/eaton-lab/toytree/actions/runs/47917460049 passed all six
platform jobs on `7961db95`: full Linux (9,936 passed, 1,148 skipped, 212
archived-research deselections), Python 3.10, Python 3.14, Numba, macOS and Windows.
The next job failed before executing tests because `ubuntu-latest` had moved to
Ubuntu 26.04, for which setup-python has no Python 3.12.4 binary.

The historical-replay job now pins Ubuntu 24.04, which is listed for Python
3.12.4 in the actions/python-versions manifest. Its exact Python/NumPy/SciPy
versions, required replay flag, equality assertions and serial dependency order
are unchanged. A release-policy regression checks the runner pin. This runner
correction does not change package source or invalidate the platform results;
the publication workflow must still pass every gate on its exact tagged source.

Local follow-up passed 35 release-policy tests (one docs-extra skip), both exact
historical-draw replays, 80 CPU Bayesian/runtime/checkpoint tests (two captured-
environment skips), and all 86 documentation/release tests. The Bayesian run
used the freshly installed optional stack, peaked at a sampled 478.77 MiB RSS,
and retained one PyTorch warning about a read-only NumPy input buffer. The
adapter reads these observation tensors without in-place updates; the warning
does not indicate a failed density or gradient comparison. Base and export
installations do not import this optional backend.

The documentation build completed without issues. Versioned assembly produced
617 files, and verification confirmed deployment checksums and preservation of
the frozen published 3.x site. These outputs remain local; no documentation was
deployed.

## Exact-build replay follow-up

The tagged publication attempt
https://github.com/eaton-lab/toytree/actions/runs/47927121956 passed all six
platform jobs but stopped at exact historical replay. Matching Python, NumPy
and SciPy version labels was insufficient: the hosted PyPI-wheel environment
differed from the stored liabilities by at most `1.33e-15`. Publication was
skipped and its repository gate was disabled again.

Fresh local conda-forge and PyPI-wheel environments both replayed exactly,
showing that the discrepancy cannot be attributed to version numbers or package
channel alone. The original passing environment uses conda-forge builds and an
AVX2 CPU. A 36-package explicit lock now records the Python, NumPy, SciPy, BLAS
and compiled-library dependency builds with SHA256 hashes. The replay job uses
a checksum-verified micromamba binary and limits CPU dispatch to the reference
profile. These controls apply only to historical replay; normal package and
optional-backend jobs retain their default numerical dispatch.

The isolated hosted diagnostic
https://github.com/eaton-lab/toytree/actions/runs/47936004193 passed both stored
fixtures with the locked environment, both with default dispatch on its AMD
EPYC runner and with the explicit reference profile. Local controls also passed
under Haswell, Sandybridge and Nehalem BLAS dispatch. These checks establish a
working exact-replay setup, not a general promise of bitwise portability across
all numerical builds and processors. Sampler code, fixture bytes, random-stream
order checks and exact-equality assertions are unchanged. The full release
workflow must still pass on the final tagged candidate before publication.

## Publishing-action correction

Run https://github.com/eaton-lab/toytree/actions/runs/47937845863 validated
`66c8c0bd` successfully through all six platform jobs, exact historical replay,
the CPU Bayesian backend, versioned documentation, and clean wheel/sdist
installation. The full Linux suite reported 9,936 passed and 1,148 skipped.

The subsequent upload failed with HTTP 403. Its publishing-action pin,
`27b31702a0e7fc50959f5ad993c78deac1bdfc29`, is a February 2021 commit that predates
Trusted Publishing. It attempted legacy token authentication instead of the
configured OIDC exchange. PyPI's version endpoint still returned 404 after the
failure; no GitHub release was created. The publication switch was disabled.

The replacement pin is upstream v1.14.3,
`7245906fb61fa33a13554f9d5fb856fe61758086`. GitHub verifies its signed release tag,
and the action source implements OIDC credential exchange when no password is
supplied. A release-policy regression checks this audited pin, the job's
`id-token: write` permission, and absence of static authentication inputs.
The required environment review, exact-tag check, same-run artifact upload,
and stable-documentation gate remain in place. No package or numerical source
changes are needed for this correction.

All 39 release tests passed against a clean export of the candidate index, and
the checksum-verified actionlint binary accepted the workflow. The corrected
publishing action still requires a hosted publication attempt; its authentication
cannot be established by these local policy checks alone.
