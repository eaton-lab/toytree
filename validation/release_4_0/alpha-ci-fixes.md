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
