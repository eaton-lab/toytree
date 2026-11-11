# Final proposal-budget verification

Adaptive search retains partial scans between chunks. At the global proposal
limit it now ends an unfinished scan and tries already evaluated improving
candidates in descending local-score order, using only remaining full fits.
Candidates undergo complete pruning checks before and after fitting. Acceptance
and numerical tolerances are unchanged. The partial scan cannot certify a
neighborhood, including after an accepted move. No new proposal or restart is
created during finalization. Intermediate continuation and fixed allocation
are unchanged.

## Saved-case replays

`replay.py` reuses the inputs and limits of the frozen
`../search_strategy_comparison` study, without overwriting its results.
Both cases use 300 simulated sites, seed 73, short internal edges and random
starting trees. Python 3.12.4, NumPy 1.26.4, SciPy 1.14.0; BLAS/OpenMP threads 1.

| Taxa | Proposal limit/used | Fit limit | Previous fits | Current fits | Previous log likelihood | Current log likelihood |
|---|---:|---:|---:|---:|---:|---:|
| 30 | 180 | 40 | 4 | 5 | -4447.094607640091 | -4442.637112604643 |
| 100 | 600 | 80 | 4 | 5 | -13088.510666645494 | -13080.296136702350 |

Both results remain incomplete. These deliberately selected failure cases show
that the pending candidates are now verified; they do not establish broader
search superiority or runtime improvement. Full chunk records are in
`results.json`. Original frozen outcomes remain an earlier-version baseline.

Reproduce from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python validation/search_final_budget/replay.py
```

## Checks

Targeted continuation, allocation and deadline-harness tests: 46 passed after the final boundary correction.
New tests cover exact and partial final-scan boundaries, zero/one/multiple
remaining fits, numerical failure during final
fitting, independent pruning scores, immutable inputs and earlier snapshots,
unchanged proposal counts, and incomplete-neighborhood reporting. Existing tests
compare intermediate continuation with uninterrupted work.

The sequence-search notebook was executed and published with saved outputs.
The documentation build succeeded. Public signatures and defaults are unchanged.

The broad inference/core/distance/modification/simulation/I/O regression run
passed 2,843 tests, with one intentional alien-tree skip and the known unrelated
`test_public_docs_have_scoped_statuses_without_selector_claims` failure (missing
“Compatibility only” wording in the time-tree documentation). See
`regressions.txt`. This run began before the exact-boundary correction; the
46 targeted tests above were rerun afterward on the final code.
Desktop and 390-pixel tutorial rendering were inspected. Expected incomplete
search warnings remain visible. Saved notebook outputs contain no execution errors.
