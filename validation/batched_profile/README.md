# Cached scalar verification probes after compatible batching

This study profiles the opt-in batched NNI search and accelerates a remaining
scalar likelihood calculation. It changes no search policy, derivative check,
acceptance tolerance, optimizer budget, or public signature. The preceding
[compatible-batching study](../compatible_nni/README.md) measures the larger
scheduling improvement separately.

## Motivation and implementation

The baseline mammal profile (`profile.txt`, cumulative times overlap) spent
1.011 of 1.565 profiled seconds in eight fits, including 0.786 seconds in three
parameter fits. It made 3,213 cached fixed-edge objective calls, accounting for
0.156 seconds. Joint fitting, rather than applying topology edits, now dominates.
Profiling overhead means these are attribution measurements, not benchmark times.

The optional compiled pruning backend now evaluates single-edge scalar probes
in a small compiled positive-state calculation. It reuses the existing category
factors, checked transition matrices, pattern counts, and stable mixture
reduction. It does not replace numerical checks with analytical derivatives.
The factors already include the stationary prior. Invalid transitions fall back
to the existing error-reporting path; groups containing several stored edges
retain their existing allocation and full evaluation. Default NumPy behavior is
unchanged. Compilation is cached and excluded from warmed timings.

## Paired measurements

All search timings enable compiled pruning and NNI, coordinate branch fitting,
candidate screening, and compatible batching. Only the cached objective differs:
`reference_edge.py` freezes the previous objective and `benchmark.py` switches
between it and the production implementation. Each dataset has two warm-up pairs
and five measured pairs in alternating order. Timers include the public search
call, excluding external rescoring. Instrumented work counts are measured
separately. Numerical libraries use one thread. Tests did not run concurrently.

| Empirical input | Before (s) | After (s) | Runtime reduction | phangorn (s) | Remaining ratio |
|---|---:|---:|---:|---:|---:|
| woodmouse | 0.3131 | 0.2804 | 10.4% | 0.043 | 6.52× |
| laurasiatherian | 1.3183 | 1.2734 | 3.4% | 0.254 | 5.01× |

These are medians from `production.json` and fresh `phangorn.tsv` timings.
`reference.R` records phangorn 2.12.1, matching HKY assumptions, estimated
frequencies, constant rates, and starting tree path lengths. R timing includes
`pml` initialization and optimization; both tools exclude input reading and
starting-tree construction. Search policies and stopping rules are not identical.
This is a matched-workload comparison, not a claim of equivalent algorithms.
The small mammal gain should be interpreted cautiously given timing variability.

Three parameter-fit workloads (1,000 sites, one warm-up and three paired measured
repetitions) give the following medians in `scaling-summary.json`:

| Taxa and model | Before (s) | After (s) | Runtime reduction |
|---|---:|---:|---:|
| 30, HKY + four gamma categories | 0.7869 | 0.7134 | 9.3% |
| 30, GTR | 0.5688 | 0.5324 | 6.4% |
| 100, HKY | 1.2764 | 1.1638 | 8.8% |

This study does not measure peak memory, cold compilation, or larger trees.
`prototype.json` preserves the exploratory run; `production.json` is the final
production comparison. No speed-parity claim is supported by these results.

## Correctness evidence

`check.py` independently rescores all 20 empirical ToyTree endpoints and six R
endpoints with the frozen NumPy pruning implementation. Agreement is within
1e-7 log-likelihood units; topologies, proposal/refit counts, stop reasons, and
completion/verification flags match between paired ToyTree runs. Starting-tree
path sums match the saved R inputs. All 18 scaling-fit scores agree between
implementations; these fit rows retain numerical results rather than serialized
endpoints and are not included in the frozen-reference endpoint rescore.

The cached-edge tests compare objectives with full pruning across six models,
three rate mixtures, both ambiguity policies, binary and unary roots,
polytomies, zero lengths, and two-tip trees. Additional tests exercise rare
frequencies, tiny/long probes, invalid lengths, and evaluation accounting.
Existing derivative-failure injection and multi-edge allocation tests remain.
See `regressions.json` for the complete inference and relevant regression runs.

The batching study separately checks rollback, fallback, budgets, terminal
neighbor audits, and simulated topology recovery. Neither set of limited
examples guarantees recovery of the global optimum or identical outcomes for
all future inputs. Screening and batching remain opt-in.

## Reproduce

From the repository root, using the development environment:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.batched_profile.benchmark
python -m validation.batched_profile.scaling
Rscript validation/batched_profile/reference.R
python -m validation.batched_profile.check
```

Software versions and source hashes are in `environment.json`; R session details
are in `R-session-and-strategy.txt`. The saved baseline profile is for attribution
before this optimization; rerunning its driver profiles the current code.

Joint model fitting and whole-tree likelihood evaluation remain the main targets.
A larger improvement will require reducing their cost or changing the optimization
schedule with separately validated convergence and quality behavior. Removing
verification merely to improve a timing number is not part of this change.
