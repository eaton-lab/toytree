# Clean-cache recheck of local optimizations

2026-10-12. After discovering imported-helper cache contamination, rerun the
current source and three earlier prototypes together in a fresh Numba cache.
Two warm-ups, five alternating measured rounds, one thread, CPU 2; 100 tips and
1,000 sites. Every reported local score is independently evaluated, and retained
transforms additionally match existing lengths, counts, status, and sweep count.

| Local scan | Current source | Retained transforms | Adaptive scaling | Fisher steps |
| --- | ---: | ---: | ---: | ---: |
| Constant rate | 0.28816 s | 0.22114 s | 0.23873 s | 0.27018 s |
| Four gamma categories | 1.27157 s | 1.01562 s | 1.13000 s | 1.22791 s |

Timings vary visibly across some rounds; preserve the raw observations and do not
compare absolute times with a different session. The most promising arithmetic
reuse, retained transforms, proceeds to paired complete-search measurements in
`../retained_checked/`. The Fisher experiment changes heuristic stopping behavior
and must not be described as equivalent arithmetic or adopted solely from this
small speed measurement. Neither it nor adaptive scaling is adopted here.

Reproduce with an empty cache path and no overlapping workload:

```sh
NUMBA_CACHE_DIR=/tmp/new-empty-toytree-recheck-cache \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -m validation.fast_search.recheck_local.check_and_time
```

`source-manifest.json` records source hashes. `summary.json` contains medians;
`check_and_time.json` retains scores and evaluation counts for each round.
