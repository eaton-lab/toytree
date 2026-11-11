# Joint-fit scheduling and starting-point tradeoffs

## Findings and implementation

Tracing the batched mammal search found 362 full joint objective calls across
three fits. Only six exactly repeated points were observed; they consumed about
0.013 of 0.496 seconds of objective time. Caching those points would not explain
the remaining gap. `trace.py` records calls without changing evaluation.

Increasing L-BFGS-B's correction history from 10 to 20 or 50 produced only small
search-time differences (`history.json`). The production optimizer's history,
tolerances, preconditioner, and fallback remain unchanged.

A separate experiment stopped after the first **verified** starting point.
This produced a meaningful benefit and is now available explicitly through
`TOYTREE_JOINT_STARTS=first_verified`. The default `all` still compares all supplied
starting points. The option applies to joint parameter fits, including those
inside joint tree search, with either evaluator backend. It leaves fixed-model
branch fitting unchanged. Invalid values raise before joint optimization.

Every attempted start retains optimizer convergence, fresh analytic gradients,
adaptive numerical derivatives, projected stationarity, feasible perturbation,
nonworsening, and flatness checks. A failed first start still falls back to the
next. Diagnostics contain only attempted starts; unattempted starts are not
claimed to be checked. No verification tolerance or budget was loosened.

This is a change in search policy, not a mathematically equivalent kernel
optimization. A verified local optimum can be worse than a different verified
local optimum. An explicit test constructs exactly that situation and checks
that the two policies intentionally select different results. The default is
therefore unchanged. This feature does not establish general preservation of
inference quality relative to comparing starts.

## Matched empirical searches

All other settings are identical: compiled pruning/NNI, coordinate branch
fitting, screening, and compatible batching. Five alternating measured pairs
follow two warm-up pairs. Numerical libraries use one thread; no tests or other
timing jobs ran concurrently. Timers cover the public search call and exclude
external verification, input parsing, and starting-tree construction.

| Dataset | All starts (s) | First verified (s) | Reduction | phangorn (s) | Remaining ratio |
|---|---:|---:|---:|---:|---:|
| woodmouse | 0.2821 | 0.1704 | 39.6% | 0.047 | 3.63× |
| laurasiatherian | 1.2967 | 0.9938 | 23.4% | 0.251 | 3.96× |

`production.json` records production-code runs, independently of the earlier
prototype run (`prototype.json`). The internal legacy mode label `compiled` in
these records means first-verified; both modes already use compiled evaluation.
`production-work.json` measures work separately from the timing run.

Fresh phangorn 2.12.1 timings use the same HKY model assumptions, estimated base
frequencies, constant rates, input topology, and starting path lengths. R timing
includes `pml` initialization and optimization, excluding data reading and start
construction. Optimization and topology-search schedules differ, so these are
matched-input/model comparisons rather than identical-work measurements.
The host's nonfatal `timedatectl` warning is unrelated to inference.

The saved search endpoints retain the same topology, proposal/refit counts,
stopping reasons, and completion/verification flags. `check.py` independently
rescores all 20 ToyTree and six R endpoints with the frozen NumPy evaluator;
reported scores and paired ToyTree results agree within 1e-7 log-likelihood units.
Speed parity has not been reached. No peak-memory or cold-compilation claim is made.

## Noisy data and failure tests

Six 20-tip simulations use 300 sites, variable branch lengths, unequal base
frequencies, alternating HKY/GTR models, and constant or four-category gamma rates.
The starting topology comes from distance inference, and the fit estimates rate
parameters and frequencies on that fixed topology. Both starting policies pass
verification and return scores agreeing within 1e-7. `quality.py` independently
rescores each of these twelve fits with frozen NumPy pruning and verifies that
fitting preserves the starting topology. These are **fixed-topology** stress
checks, not simulated comparisons of complete topology searches.

The focused policy tests verify the unchanged default, explicit unequal-optima
tradeoff, fallback after independent gradient rejection despite optimizer success,
and rejection of unknown policies. Existing failure-injection and joint-search
regressions run with the opt-in policy as well. Actual test results are saved in
`regressions.json`.

## Reproduction

From the repository root in the development environment:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.joint_schedule.trace
python -m validation.joint_schedule.history
python -m validation.joint_schedule.benchmark
python -m validation.joint_schedule.quality
Rscript validation/joint_schedule/reference.R
python -m validation.joint_schedule.check
```

The trace/history drivers examine the current default implementation. The quality
and prototype drivers retain the separately saved first-verified prototype;
`benchmark.py` measures the production environment switch. Versions and hashes
are in `environment.json`; R session details are saved separately. Prose-only
tutorial changes reuse existing verified notebook outputs, then republish and
rebuild the documentation.

The remaining work should target the cost and scheduling of full likelihood and
model-gradient evaluations, with larger and more difficult complete searches.
Further policy changes need explicit quality comparisons; neither an improved
runtime nor passing local numerical checks guarantees a globally optimal tree.
