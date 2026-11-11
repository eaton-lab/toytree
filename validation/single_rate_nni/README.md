# Single-rate local likelihood reduction

For a one-category rate mixture, its normalized weight is exactly one. Local
NNI evaluation now uses that category's log likelihood and score directly,
instead of log-sum-exp and posterior category responsibilities. Unknown sites
still contribute zero. Multi-category mixtures retain the existing calculation.
This applies to both NumPy and optional compiled local evaluators. Search budgets,
full refits, tolerances, and independent numerical checks are unchanged.

The frozen `reference.py` retains the preceding local evaluator. The benchmark
patches only the changed methods in its before configuration. It uses both
compiled backends, warm compilation, three interleaved fresh-process repetitions,
and the same empirical search cases as the transition study. `check.py` verifies
identical topology, search work, stopping/verification flags, and scores within
1e-7, and independently rescores endpoints using frozen NumPy full pruning.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.single_rate_nni.benchmark
python -m validation.single_rate_nni.check
```

These are two small empirical workloads. Host variation and different phangorn
search/verification work prevent interpreting ratios as pure implementation
language effects. This is another incremental improvement, not speed parity.

## Results

| Complete bounded search | Before median (range), s | After median (range), s | Median reduction |
| --- | ---: | ---: | ---: |
| woodmouse | 2.007 (1.715–2.054) | 1.544 (1.519–1.867) | 23.1% |
| laurasiatherian | 13.825 (11.047–13.883) | 12.685 (10.489–12.835) | 8.2% |

All three paired repetitions improve, but variation is material: woodmouse's
paired reductions range from 7.0% to 24.9%, and the mammal reductions from 5.1%
to 8.2%. Treat these medians as descriptive, not a universal speedup prediction.
Memory is effectively unchanged (about 218 and 233 MiB). All 12 endpoints pass
independent rescoring and retain topology, search work, and stopping flags.

The separate incremental coordinate warm-start experiment is documented in
[its record](../incremental_branch). Its slower prototype is not enabled.

## Regression checks

The complete inference suite passes with each backend configuration: **2,105
passed, 1 skipped**, with two expected deprecated-parsimony warnings. The existing
skip concerns the alien-tree redesign. Detailed logs are saved here. The
changelog and validation links were updated and the documentation rebuilt.
