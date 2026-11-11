# Matched refresh after hot point and compiled verification-cache integration

Development-only record; parity is **not** established. `implementation.json`
and `implementation.zip` bind sources and dependencies to a fresh isolated Numba
cache. One warm-up and five alternating measured repetitions per implementation
use one thread and CPU 2. No other benchmark or test workload overlapped.

| Case | ToyTree median (s) | phangorn median (s) | Ratio |
| --- | ---: | ---: | ---: |
| HKY, 100 tips, seed 17 | 2.5512 | 1.862 | 1.370 |
| HKY, 500 tips, seed 17 | 13.8533 | 7.453 | 1.859 |
| GTR+gamma, 100 tips, seed 17 | 12.8799 | 9.799 | 1.314 |

All 30 measured outputs passed independent NumPy rescoring and recovered the
generating topology. ToyTree's final scores are slightly higher (about
0.00021–0.00040 log-likelihood units), not evidence of meaningful biological
superiority. Both implementations estimate model parameters and base frequencies;
phangorn's explicit `statefreq="estimated"` setting was checked against its
installed `optim.pml` implementation.

This pilot does not include the other primary cases, standard-route timings,
empirical controls or long-alignment controls. It does not satisfy the full
performance or quality acceptance panel. Larger-tree scaling remains the largest
observed speed deficit in this subset. The unintegrated guarded-scaling and
other prototype experiments are absent from this production snapshot.
