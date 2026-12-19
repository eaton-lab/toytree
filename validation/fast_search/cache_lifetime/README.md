# Release exploratory likelihood buffers before final certification

The fast search used to retain its validation context, full directional cache,
proposal references, and compiled sweep workspace while creating the independent
final fitter. The proposal objects also own the cache, so dropping only one
variable would not release it.

The implementation now drops the validation-only context after extracting its
masks and mixture, constructs a sweep workspace only after accepting a move, and
releases all exploratory owners after materializing the final candidate. Final
fitting and independent verification still run in full. Failure still returns the
same verified checkpoint. No scientific algorithm or tolerance changes.

## Fresh-process measurements

`reference.py` preserves the prior fast driver with the already adopted partial
scaled restart. `benchmark.py` runs five alternating before/after pairs, after one
warm-up pair, on the 500-tip HKY primary input (2,000 sites, seed 17). Runs use CPU
2, one BLAS thread, fresh processes, and a 300-second limit. There were no
concurrent tests or benchmarks. Input loading and independent rescoring are
excluded from the search timer; peak process RSS includes the whole worker.

| Measure | Before | After |
| --- | ---: | ---: |
| Median peak process RSS | 1,125.92 MiB | 763.22 MiB |
| Median warm search runtime | 18.385 s | 18.039 s |

The memory reduction is **32.2%**. Runtime changes by only 1.9%; do not present
this as a substantial speed advance or combine this timing with separate
phangorn runs. Every paired serialized tree, reported score, proposal count,
refit count, and stopping reason is identical. All endpoints also pass independent
NumPy rescoring and recover the generating splits. Raw records and source hashes
are retained in `results/`; `summary.json` contains paired checks.

New weak-reference tests verify that the validation context is gone before
fitting and that the cache and sweep buffers are gone before final certification.
A separate test forbids sweep allocation when no move is accepted. The focused
selection passed 21 tests, including failed-certification fallback and budgets.

## Remaining cost, not a timing comparison

`profile500.*` profiles the updated complete search after warm-up. In a 15.74 s
profiled call, local refinement accounts for 5.75 s of exclusive time; instrumented
compiled forward and reverse kernels take 2.47 and 2.76 s, respectively. The
search makes 2,982 proposals and 77,022 local scalar evaluations across its two
topology stages. These profiler times overlap inclusive caller totals and must
not be summed with them or treated as fresh benchmark medians.

The bulk of remaining work is already compiled. Simply moving Python proposal
orchestration into another compiled wrapper is not supported as the next major
speed target by this profile. Further proposals should target the numerical
kernels and their data layout, while keeping the independent checks and measuring
complete-search benefit. The full primary panel and broader reference comparisons
remain incomplete; this memory reduction does not establish speed parity.

The final broad selection passed **3,523 tests**, with the existing alien-tree
skip and one known unrelated release-ledger wording test deselected. Ruff passes
the changed production code, tests, and measurement drivers. See
`regressions.json`. Public tutorials and changelogs were intentionally not updated.
