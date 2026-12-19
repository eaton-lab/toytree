# Rejected single-rate specialization and compiled-cache audit

2026-10-12. This development-only experiment splits the single-rate spectral
point calculation from the mixture loop and computes cancellation-fallback
transition derivatives once per point. Numerical checks preserve local lengths,
scores, evaluation counts, and independent positive-state scores. The candidate
is **not adopted** because it is slower.

Two warm-ups and five alternating measured local-neighborhood scans, 100 tips,
1,000 sites, one thread, CPU 2. `reference.py` freezes the coordinate source;
`coordinate.py`, `quartet.py`, and `refine.py` contain the candidate. Reproduce:

```sh
NUMBA_CACHE_DIR=/tmp/new-empty-toytree-cache \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -m validation.fast_search.constant_point.check_and_time
```

| Clean-cache local scan | Existing source | Candidate |
| --- | ---: | ---: |
| Constant rate | 0.22450 s | 0.30977 s |
| Four gamma categories | 1.04297 s | 1.04778 s |

The unchanged mixture arithmetic agrees in speed with an isolated cache. Using
the pre-existing repository cache, the existing kernel instead measured 0.18341 s
and 0.87332 s. This exposes a source/cache correspondence problem: Numba does not
invalidate cached callers when imported helpers change. Fresh worker processes
alone do not eliminate that problem. The experiment does not establish which
historical helper version each old cached caller contained.

Earlier timings using that shared cache are historical observations, not
reliable measurements of their accompanying source snapshots. Independent score
checks remain useful correctness evidence, but do not prove binary provenance.
The complete benchmark now binds an isolated cache to a source snapshot, includes
all ToyTree Python helpers and benchmark workers, records dependency versions,
and refuses to append measurements after source/configuration changes. A new
matched phangorn comparison is required before asserting current speed ratios.
