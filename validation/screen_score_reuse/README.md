# Reusing scalar screening objectives

The integrated implementation returns initial and final objective values
from the scalar quartet sweep instead of evaluating the complete quartet again.
It retains the same scalar updates and returns total log likelihood by undoing
the scalar objective's site-count normalization. Near decision thresholds it
recomputes the initial and final scores using the existing quartet evaluator.
The checked candidate fitter and whole-tree acceptance checks remain unchanged.

The first pilot repeated the entire sweep near thresholds, causing avoidable work.
That version and its timings are retained as `pilot-*`. The revised candidate only
rescores the two states. `drift-*` records the first revised empirical run; the
latest run is `sweep.json`. Do not select the most favorable run as the headline.

## Evidence so far

The revised simulated-workload medians were:

| Case | Existing | Prototype |
| --- | ---: | ---: |
| 30 tips, constant rates | 0.39861 s | 0.36264 s |
| 30 tips, gamma rates | 1.93592 s | 1.82650 s |
| 100 tips, seed 11 | 1.16599 s | 1.09170 s |
| 100 tips, seed 23 | 1.17041 s | 1.08638 s |

These suggest 6–9% improvements, but empirical timing is unsettled. The first
revised mammal run gave 0.95030 versus 0.71224 seconds; the latest gave 0.91786
versus 0.96719 seconds. Both contain substantial drift. The latest woodmouse
medians were 0.13637 versus 0.13334 seconds. These preliminary results motivated the CPU-pinned repeats and failure-path
tests recorded below. This record does not claim an empirical speedup or progress toward parity
based on those unstable medians.

All runs are single-threaded and alternating within pairs. Empirical runs use two
warm-ups and five measured pairs; simulations use one warm-up and three pairs.
Parsing, starting-tree construction, independent rescoring, and instrumentation
are outside the timer. Internal inference verification remains included. Tests
and benchmarks do not overlap.

The kernel checks passed 702 point/sweep comparisons across six nucleotide models
and three rate mixtures. Sweep lengths, evaluation counts, and statuses agree
exactly with the existing sweep. Reused start/end scores agree with the independent
quartet evaluation within absolute 1e-9. Some checks are unchanged scalar-point
controls. Twenty endpoints from each empirical run were checked against frozen
NumPy pruning within absolute 1e-7; the latest checker also verifies paired
proposal counts, topology, and stopping metadata. Every simulated endpoint is
independently rescored, and input trees remain unchanged. The final simulated
pairs match on topology, scores, proposals, and full-refit counts.

The six R endpoints checked by `check.py` and its comparator timings are saved
from the earlier adaptive-pruning study, not new R runs. The resulting ratio is
not a contemporaneous phangorn comparison. This section describes prototype evidence; the production checks are recorded
separately below.

## Prototype acceptance work (subsequently completed below)

Assess the larger simulation improvement with more paired repetitions and inspect
screening-only timings separately from whole-search timing. Before integration,
test nonfinite objectives, impossible patterns, zero sweeps, cancellation,
invariant categories, score normalization, and threshold fallbacks explicitly.
Use a scale-aware roundoff margin for long alignments. Preserve the existing
two-value optimizer and three-value sweep interfaces with wrappers when exposing
the scored variants internally. Do not weaken acceptance tolerances.

Run the scripts sequentially with BLAS thread settings fixed to one:

```text
python -m validation.screen_score_reuse.check_kernels
python -m validation.screen_score_reuse.benchmark
python -m validation.screen_score_reuse.scaling
python -m validation.screen_score_reuse.check
```


## Production implementation and additional checks

`optimize_scored` returns the initial and final mean negative log likelihoods;
`optimize` retains its existing length/count return. `sweep_scored` converts the
scores to total log likelihood; `sweep` retains its length/count/status return.
The screen rejects nonfinite scores and independently rescores close decisions
using the original evaluator. The fallback margin scales with the magnitude of
total likelihood; the existing acceptance tolerances are unchanged. Public APIs
and defaults, full checked fits, and whole-tree acceptance remain unchanged.

The CPU-pinned prototype repeat used CPU 2, three warm-up pairs, and nine measured
pairs. Medians were 0.13240 → 0.12993 seconds for Woodmouse and 0.72520 → 0.68446
seconds for mammals. All 36 endpoints passed independent rescoring. Isolated
screening medians across seven pairs were 0.05744 → 0.05673 seconds for constant
rates and 0.19044 → 0.18449 seconds for gamma rates. These isolate screening,
excluding cache construction, and do not establish a whole-search speedup alone.

The expanded kernel study passes 1,494 comparisons, including zero, 1e-12, and
long starting edges; zero, one, and two sweeps; six models; and three mixtures.
Production lengths/counts/status match the frozen sweep exactly. Regular tests
also compare scored and legacy interfaces with independent likelihoods. Six new
failure/threshold tests cover ordinary reuse, close initial/final decisions,
large-magnitude scores, NaN, and infinity. The final focused suite passes 27 tests.

The canonical search notebook received prose-only changes; verified code outputs
were retained. Publication and an isolated documentation build passed, and the
rendered HTML includes the new explanation and validation link. No figures changed
and no live desktop/narrow browser inspection is claimed.


## Final empirical measurement and regression results

The integrated version was compared with the frozen pre-change screen using
CPU 2, three warm-up pairs, nine measured pairs, and one BLAS thread. The fresh
phangorn 2.12.1 run used the same affinity/thread settings and saved inputs/model,
with three measurements after warm-up. Optimizer policies differ between packages.

| Dataset | Frozen screen | Integrated reuse | Fresh phangorn |
| --- | ---: | ---: | ---: |
| Woodmouse | 0.13489 s | 0.13135 s | 0.043 s |
| Mammals | 0.98855 s | 0.86617 s | 0.251 s |

The median-of-times reductions are 2.6% and 12.4%; median within-pair reductions
are 2.0% and 10.0%. Substantial drift remains: two Woodmouse pairs regress by
34–43%, and earlier mammal runs were faster in absolute terms. Do not treat these
percentages as stable guarantees or compare absolute times across separate runs.
The earlier pinned prototype repeat and simulated cases provide additional
positive evidence, but this is an incremental improvement, not parity. The fresh
ratios are 3.05× and 3.45× phangorn, with the same timing caveat.

All 36 integrated empirical endpoints and six fresh R endpoints passed independent
NumPy rescoring. Paired ToyTree topology, score, proposal count, and termination
metadata agree. R reached the same topologies; identical optimized parameter
values are not required.

The final broad run passed **3,291 tests**, with one intentional alien-tree skip,
one unrelated deselection, and three existing warnings. It covers inference,
core, distances, and modification/rooting tests using the compiled pruning and
coordinate backends with the default joint-start policy. The initial run under
`first_verified` passed 3,289 and failed two tests that explicitly expect the
default two-start behavior, plus the unrelated documentation assertion. Both
policy-sensitive tests pass in the final default-policy run. The unrelated test
`test_public_docs_have_scoped_statuses_without_selector_claims` requires the exact
phrase `Compatibility only` in the unchanged ultrametric notebook; it remains
unresolved and was excluded only from the final rerun. Ruff passes. The final
focused 27-test run additionally includes the extended scored-interface checks.

Production benchmark reproduction (sequentially, single-thread environment):

```text
python -m validation.screen_score_reuse.production_benchmark
taskset -c 2 Rscript validation/screen_score_reuse/reference.R
python -m validation.screen_score_reuse.production_scaling
python -m validation.screen_score_reuse.check_production
python -m validation.screen_score_reuse.check_production_boundaries
```


The final integrated simulation repeat independently rescored 24 endpoints and
matched topology, scores, proposal counts, and refit counts. Current → integrated
medians were 0.38833 → 0.35762 seconds (30 tips, constant), 1.54556 → 1.43703
seconds (30 tips, gamma), 1.15505 → 1.05687 seconds (100 tips, seed 11), and
1.16661 → 1.04732 seconds (100 tips, seed 23): reductions of 7–10%. These runs
support retaining the optimization despite noisy empirical absolute timings.
