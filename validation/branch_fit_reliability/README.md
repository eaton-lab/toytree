# Branch-only fitting reliability

## Failure and bounded repair

The adaptive-search study found a shared initial-fit failure for 30 taxa,
`short_internal`, simulation seed 53, and the random starting topology.
Search first materializes its edge-cache representation. Fitting that exact
representation reproduces the failure; fitting the original drawing alone does
not. `start.nwk` preserves the materialized start at 17 significant digits,
and `alignment.fasta` preserves the 300 simulated sites. These fixtures avoid
relying on future generator or traversal changes.

The check was correct, not an incorrect rejection caused by derivative noise.
After L-BFGS-B stalled and SLSQP reported success, the freshly evaluated
projected gradient was 1.1115774746386365e-5 against the unchanged 1e-5 limit.
Independent finite differences agreed (largest offending coordinate about
-1.1143e-5). Feasible probe improvement was only 3.2152e-13 per site; objective
change alone was insufficient to establish stationarity.

One L-BFGS-B restart from the successful SLSQP endpoint took six iterations and
eight objective evaluations, reducing the projected gradient to
1.0641195543155864e-6. Total log likelihood is -4505.522336263627. It then passes
the existing derivative, feasible-improvement, initial-score, and flatness checks.
The regression separately perturbs every fitted edge and evaluates full-tree
likelihoods without the fitter's verification cache.

The new stage runs only after a successful, finite SLSQP fallback with a fresh
finite score still above tolerance. It is attempted once, with the caller's
`max_iter` and existing optimizer controls. Failed or still nonstationary
refinements raise. Normal successful fits do not acquire another optimizer
stage. All stage iterations/evaluations are included in the existing solver
report. No API, model, numerical tolerance, or topology-search allowance changes.
A full refit remains one refit for search accounting; its additional internal
optimizer work is reported by the fitter. Joint parameter fitting is unchanged.

## Differential study

`reference_sequence_tree.py` freezes the preceding implementation. `study.py`
runs initial search fits on 6, 12, and 30 taxa; short internal branches and
unequal branches with four-category gamma rates; seeds 41 and 53; and BIONJ
and random starts. Each of 24 configurations has three repetitions per version,
for 144 outcomes. No topology moves are run. `results.json` retains all
outcomes, solver work, timing, and failure-check values; `environment.json`
records software versions. Numerical libraries use one thread.

- Before: 23/24 configurations succeed; the saved case fails all three times.
- After: 24/24 succeed, including the saved case in all three repetitions.
- All 69 previously successful repeated fits have exactly unchanged likelihoods.
- The saved case uses 85 total optimizer iterations and 170 objective evaluations,
  versus 79 and 162 before rejection. Final verification is still performed.
- Overall observed median elapsed time is 0.1765 s before and 0.1761 s after.
  The recovered case's medians are 0.6874 s before rejection and 0.6924 s after
  successful verification. These are diagnostic timings, not a speed claim.

These datasets were used to investigate a known failure and are not a new
held-out accuracy benchmark. Successful local fitting does not demonstrate a
global branch optimum or a better topology. Full adaptive searches have not
been rerun, and the preceding study's saved failures have not been overwritten.
The bounded restart does not promise recovery of all difficult fits.

## Reproduction

Run from the repository root:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python validation/branch_fit_reliability/study.py

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -m pytest tests/infer/test_branch_fit_reliability.py -q
```

The study regenerates its result file. The fixture itself is static. The
original simulation generator is in `validation/search_recovery/study.py`;
`data(30, "short_internal", 53)` creates the source alignment and starts.

## Regression and documentation checks

The complete inference suite and relevant core, distance, modification,
simulation, and I/O regressions finished with **2,825 passed, one intentional
skip, and one previously recorded unrelated failure** in 139.94 seconds.
The failure is the time-tree documentation wording assertion in
`tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`;
the skipped alien-tree tests remain pending redesign. See `regressions.log`.

The four new tests cover recovery, full-pruning finite differences, unchanged
input/topology/indexing, exact accumulated optimizer work, a single bounded
retry, continued rejection of failed/stalled refinements, and the unchanged
single-stage ordinary-success path. Ruff checks passed.

The fitting tutorial's prose and changelog were updated. Existing executed
notebook outputs were retained because no examples changed, then republished
with `--no-execute`. Documentation rebuilt successfully and the amended guidance
was inspected at 1280- and 600-pixel widths. The validation link targets this
repository directory and becomes publicly available when these files are
published; local publication does not upload the repository record.

## Timing outlier follow-up

The initial study's 30-tip unequal-gamma, seed-41 random start showed a 30.5%
median slowdown despite identical optimizer work and final score. Both versions
used SLSQP successfully without refinement; the new fresh-score check added eight
pruning evaluations (four categories, forward/backward), from 1,748 to 1,756.
`timing_recheck.py` repeats that case with one warm-up per version, alternating
version order, and three measured repetitions, after regressions finished.
Medians were 1.7697 s before and 1.7863 s after (+0.94%). Results and work counts
are in `timing-recheck.json`. The initial slowdown did not reproduce; elapsed
measurements vary, and no speed improvement is claimed. Documentation/browser
work overlapped portions of the original timing run, so it was not an isolated
performance benchmark.
