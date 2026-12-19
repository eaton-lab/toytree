# Automatic high-level model estimation

Development validation, 2026-10-13. Public tutorials are intentionally unchanged
pending approval of the new code organization.

## Behavior and ownership

The two tree workflows and their bootstrap functions accept DNA family strings,
optional +G category counts, or independent copies of supplied model objects.
All supported substitution groups and gamma shape are estimated by default.
Named fixed groups, or "all", retain starting values; lengths remain fitted.
Low-level scoring, distance calculation and fitting defaults are unchanged.

ML distance inference now fits a shared model on a preliminary JC69/BIONJ tree
with nonnegative fitted lengths. Pairwise ML distances use that fitted model.
Optional final-tree likelihood refinement starts from that fit and is reported
separately. The preliminary fit is available in model_estimation; the final fit
is in fitting["likelihood"]. Bootstrap draws repeat shared estimation from the
original starts. Analytical bootstrap support never changes into ML-search
support merely because the primary tree receives likelihood refinement.

Complete deletion uses identical retained columns for preliminary fitting and
pairwise distances. Pairwise deletion fits the shared model using all usable
alignment observations, then uses pair-specific comparable sites. Reports retain
the policy and column indices. Preliminary failures raise explicitly; there is
no fallback to another model. The preliminary JC69 stage can itself saturate.
The historical 8-taxon/100-site bootstrap fixture also exposes an NNLS iteration
failure on draw 14 (seed 2). This is a newly required stage, not a changed
pairwise-distance estimate: explicit resampling reproduces its rejection.
Existing accepted JC69 replicates still match the historical distance endpoints.
The regression checks surviving endpoints and explicitly reproduces additional
stage failures instead of demanding obsolete failure messages/denominators.

Unreleased sequence_model was replaced with model. Nested model, parameter-
selection and mixture controls are rejected in ML distance_kwargs, fit_kwargs
and search_kwargs. Analytical correction model settings remain in distance_kwargs.
Nondefault unused top-level ML controls are rejected on analytical-only calls.

## Independent reference

Reproduce with the repository on PYTHONPATH and single-threaded BLAS:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=. python validation/automatic_model/validate.py

The saved 4-taxon, 3,000-site alignment was simulated under GTR+Gamma with seed
43. Both implementations jointly fit lengths, frequencies, exchangeabilities,
and gamma shape on the same fixed topology, starting with uniform frequencies,
equal exchangeabilities and alpha=1. R uses phangorn 2.12.1 and ape 5.8.1;
see versions.txt. Set phangorn's statefreq="estimated" explicitly: its empirical
frequency default is not the same optimization problem.

ToyTree log likelihood: -10825.544714457445.
phangorn log likelihood: -10825.5447325148.
Absolute difference: 0.0000181. Rescoring the R tree, model and mixture in ToyTree
agrees within 2e-11. Alpha estimates are 0.70668555 and 0.70669173.
These are fixed-topology numerical checks, not evidence for identical heuristic
search endpoints or global optimality. Ordinary tests read the saved fixture;
they do not execute R. reference.R and validate.py regenerate all inputs/results.

## Cost measurements

timings.json contains three measured runs per configuration: 500 sites, K80,
4 or 16 taxa, primary inference alone or with three bootstrap draws, one BLAS
thread. Comparison is automatic kappa estimation versus fixed_parameters="all"
in the new workflow; both include the preliminary tree and length fit.
It is not a before/after benchmark of the old pairwise-only workflow.

Median seconds:

| Taxa | Bootstrap draws | Fixed model | Estimated model |
|---|---:|---:|---:|
| 4 | 0 | 0.041 | 0.114 |
| 4 | 3 | 0.170 | 0.211 |
| 16 | 0 | 0.377 | 1.307 |
| 16 | 3 | 2.561 | 4.608 |

These small development workloads quantify added fitting work, not scaling
guarantees. The 16-taxon workload is moderate for this integration check; it
does not characterize hundreds of taxa, large gamma searches, or long alignments.
No memory or public speed claim is made. Timings may vary with machine load.

## Tests

test_automatic_model.py covers model/category parsing, deterministic starts,
fixed groups, object preservation, all six model families against explicit
fixed-topology fits, gamma fitting, shared ML stages, deletion policies,
seeded resampling, injected fit failures, conflicting controls, and the saved R
reference. Existing search tests retain explicit incomplete-search and support
denominator checks; fixed-model comparisons now request fixed_parameters="all".
Existing independent references, derivatives and optimality tests remain in place.

Final regression command:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest tests/infer tests/distance tests/core tests/mod tests/io -q

Result: **4,251 passed, 1 skipped, 1 unrelated failure**, 210.14 seconds.
The failure is tests/mod/test_pl_release_status.py::
test_public_docs_have_scoped_statuses_without_selector_claims: the existing
make-ultrametric notebook lacks the expected "Compatibility only" text.
Neither that notebook nor its published page was edited for this task.
The skip is the existing disabled alien-tree suite. Simulation regression
coverage resides in tests/infer/test_sequence_tree.py and tests/core/test_alignment.py.
See regressions.log. The additional focused run passed 93 tests (targeted.log).
Production modules and the new automatic-model tests pass Ruff; changed modules
compile successfully. No numerical low-level optimizer or scoring code changed.

## Remaining limits

This pass does not estimate a separate substitution process per sequence pair,
iterate the preliminary topology/model stage, estimate custom category weights,
or certify a globally optimal topology. ML-distance bootstrap can be expensive
because each replicate performs its own preliminary fit. A strict preliminary
solver failure is an explicit failed replicate; it is never silently replaced.
Broader empirical model-recovery and scaling studies remain useful future work.
