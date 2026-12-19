# Compiled local optimization prototype

No production changes were made in this study. It tests whether a compiled local
optimizer can reduce the cost identified in `validation/search_audit_cost`.

## Custom optimizer: not retained

`kernel.py` implements an experimental bounded five-variable BFGS loop with an
Armijo search, using the existing checked transitions and local pruning kernel.
The initial strict-gradient variant (`strict_kernel.py`) reached essentially the
same likelihoods but stalled at floating-point resolution: only 1/16 probes met
its stopping rule. That implementation is not usable.

The revised prototype also recognizes the reference solver's 1e-14 function-change
criterion, conditional on its existing projected-gradient acceptance threshold.
All 16 JC69/HKY85 local probes then converged. Changing the initial inverse Hessian
from a branch-scaled diagonal to the identity did not make it competitive. The
latest aggregate optimizer time was 0.160 seconds versus 0.072 seconds for the
existing *fully verified* fits. The prototype timings do not include equivalent
independent verification, making its result less competitive, not more. Scores
agreed within 4.2e-9 on these probes. Raw variants are retained; this is not an
accepted alternative solver or evidence of general convergence.

## Compile only the objective callback

A separate prototype (`evaluate.py`) leaves SciPy's solver, bounded optimization,
independent derivative/optimality probes, and fallback rules unchanged. It compiles
transition construction, local evaluation and mixture reduction into one callback.
Single-rate observations avoid unnecessary mixture calculations.

Three paired warmed repetitions of eight local fits per model reduced the median
from 0.0337 to 0.0294 seconds for JC69 and from 0.0341 to 0.0306 seconds for HKY85.
Complete default-audit searches showed smaller improvements:

| Dataset | Reference median | Compiled callback median |
| --- | ---: | ---: |
| woodmouse | 1.450 s | 1.405 s |
| laurasiatherian | 4.597 s | 4.563 s |

All twelve search endpoints have the same topology, proposal/refit counts, stopping
reason and audit flags. Frozen NumPy pruning independently rescored them within
1e-7. Eighteen objective tests compare all six models and constant/invariant/gamma
mixtures against the NumPy local implementation, including partial ambiguity and
short branches. These tests pass; they are not a substitute for full solver
acceptance tests if a future implementation is promoted.

The roughly 3% and 0.7% full-search gains are insufficient to justify integrating
this version, particularly given its extra preparation and private dispatch path.
Production retains the existing local fitter. No new phangorn run was made in this
study; use the separately matched audit-cost record for that comparison.

## Reproduction and next target

With `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`, run modules
`validation.local_optimizer.probe`, `.callback`, `.search`, and `.check` separately.
Run `pytest validation/local_optimizer/test_objective.py` for objective checks.
The custom optimizer probes are preliminary single measurements; the callback and
search records use alternating warmed repetitions. Avoid concurrent CPU-heavy work.

Joint branch/model parameter fitting remains the next substantial target. The
current profile spends about two seconds there in three fits. Examine its objective
cost, conditioning and solver work before introducing another optimizer. A faster
individual callback is insufficient if it causes extra evaluations or does not
improve the complete workflow. All numerical acceptance requirements remain intact.
