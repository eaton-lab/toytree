# Reuse a certified joint fit at the start of a topology scan

First-verified joint searches previously optimized branches again immediately
when beginning a fixed-model scan, although the selected input was the latest
certified joint fit. The private search path now accepts that internal fit,
copies it independently, canonicalizes its tree as usual and checks the complete
likelihood before evaluating neighbors. The original solver certificate is
retained. Joint verification already checks every branch coordinate, projected
gradients, bounded perturbations and independent numerical derivatives.

Eligibility requires the existing `TOYTREE_JOINT_STARTS=first_verified` policy,
identity with the last selected parameter fit, and a passing certificate. The
public `search_sequence_tree` still performs its initial fit. Public signatures
and the default all-starts schedule remain unchanged. No check tolerance changes.

Actual fit counts omit reused fits. A private scan may start with zero remaining
refits; proposals needing a fit still obey its budget. Failed initial rescoring
costs no fit and preserves the incumbent. Nonfinite expected likelihoods are now
explicitly rejected by the complete-score comparison as well.

## Measurements

All other opt-in accelerators enabled identically, single-threaded BLAS, two
warm-ups and five alternating paired measured empirical repetitions:

| Search | Before | Reuse | Reduction |
| --- | ---: | ---: | ---: |
| Woodmouse HKY | 0.14985 s | 0.14444 s | 3.6% |
| Mammal HKY | 0.83873 s | 0.80268 s | 4.3% |

Both avoid two fits: 5→3 and 7→5, respectively. Topology, likelihood within 1e-7,
proposal counts and stopping metadata agree. The earlier prototype saved about
5%; production measurements above take precedence. Prototype work counts were
intentionally not corrected and must not be used as actual-fit measurements.

Matched saved 30/100-tip, 1,000-site inputs, one warm-up and three alternating
pairs, gave 0.85263→0.79755 s and 3.11337→2.86710 s (6.5% and 7.9%). Both use
six fits before and four after and retain complete coordinate-stall termination,
identical topologies and independently rescored likelihoods. Absolute timings
vary between studies; only within-study pairs support these reductions.

Relative to the **previously measured** phangorn 2.12.1 empirical medians of
0.043/0.251 seconds, remaining ratios are 3.36/3.20. R was not retimed here.
Inputs/models match, but numerical stopping and search policies differ. Neither
parity nor a global-optimum or general quality guarantee is established.

## Independent checks and reproduction

`check.py` rescores 20 new empirical endpoints and six previously saved R
endpoints using frozen NumPy pruning (absolute tolerance 1e-7). `final_scaling.py`
independently rescores all 12 measured larger endpoints; `check.py` checks paired
scores, topology, completion and fit counts. All passed. Ordinary tests cover
copy ownership, corrupted/nonfinite scores, missing certificates, default-policy
behavior, exact budget completion and failure propagation. Existing joint tests
also cover gamma mixtures and other model families. Failure-injection tests now
address both public and private search paths where appropriate.

Run serially with OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1, MKL_NUM_THREADS=1:

- `python -m validation.initial_fit_reuse.final_benchmark`
- `python -m validation.initial_fit_reuse.final_scaling`
- `python -m validation.initial_fit_reuse.check`

Timing runs finish before regressions begin. `reference_joint.py` and
`reference_search.py` freeze the previous implementation. Reports retain original
fit certificates rather than inventing new solver iterations. Software versions,
source hashes, tests and documentation checks are recorded in adjacent JSON files.

This removes redundant work but leaves the larger branch/model fitting and
neighborhood-evaluation costs. Future speed comparisons should profile those
remaining costs, keeping numerical acceptance requirements distinct from the
optimizer's stopping rule.

Separate instrumentation (`final-work.json`) records 170 local candidate fits
on mammals, taking about 0.436 seconds, versus two joint optimizer calls taking
about 0.139 seconds. These timings are instrumented and nested, so they must not
be added or treated as exact fractions of the uninstrumented timer. They point
back to local candidate fitting as an important remaining target.

## Final verification

The accelerated inference/core/distance/rooting selection passed **2,777 tests**
with one intentional skip and three existing warnings. The first-verified
selection passed **78 tests**. The deadline harness initially missed the newly
private search frame; its lookup was updated and the entire selection rerun.
Ruff passed. The canonical notebook received prose-only updates, retained its
verified outputs, and was published and built successfully. Generated HTML
checks passed; no live browser inspection was performed.
