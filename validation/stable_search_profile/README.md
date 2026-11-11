# Complete search after stable transitions; scalar experiment rejected

All measurements use the short-branch transition correction. Three interleaved,
fresh-process repetitions use single-threaded BLAS and warm compiler caches.
The same empirical inputs and budgets as `validation/nni_probe_cache` are used.

## Rejected scalar preparation change

`candidate_coordinate.py` hoists rate-mixture log weights and avoids broadcast
intermediates when constructing decay factors. Scalar endpoints and iteration
counts remain identical. `reference_coordinate.py` preserves production code.
The candidate was **removed from production**, because its whole-workload benefit
was not demonstrated. Reproduction scripts explicitly select the saved candidate.

| Workload | Existing median (s) | Candidate median (s) |
| --- | ---: | ---: |
| Complete woodmouse search | 1.810 | 1.852 |
| Complete mammal search | 10.708 | 11.177 |
| 30-tip constant-rate full fit | 0.1493 | 0.1528 |
| 30-tip gamma full fit | 0.6025 | 0.5888 |

The four-category scalar-only benchmark improved from 0.368 to 0.343 seconds,
but the improvement largely disappears in full fitting. Full fits preserve
identical lengths and solver diagnostics. All twelve search endpoints agree in
topology, likelihood within 1e-7, proposal/refit counts, stopping reasons, and
audit flags; frozen NumPy pruning independently checks the likelihoods.
Individual repetitions, including variability and process-memory peaks, are in
`summary.json`, `fixed.json`, `scalar.json`, and `runs/`.

These are completed bounded search calls, not necessarily completed topology
searches: woodmouse stops at its refit budget; mammals stop at a coordinate
stall. The production search remains much slower than the prior matched-model
phangorn reference, which estimated base frequencies. That R run was not repeated
here and used different optimization/verification work; do not interpret the
ratio as a pure language comparison or use the older empirical-frequency R run.

## Profile and next implementation target

`profile.txt` and `endpoint.json` come from one warmed production mammal search,
with profiling overhead. Its 10.3 seconds includes:

- 79 complete branch/model fits: 7.26 seconds cumulatively.
- Coordinate candidates: 3.35 seconds, including repeated message rebuilding,
  invalidation, factor preparation, and scalar optimization.
- Local NNI fitting: 2.57 seconds.
- Joint parameter fitting: 2.20 seconds.

These categories overlap and must not be summed. The endpoint matches the prior
stable result: likelihood -26738.726494089475, 272 proposals and 79 refits.

The next target is a compiled complete coordinate sweep, retaining the current
Newton optimizer and all public full-pruning convergence/verification checks.
For the existing eligible unrooted binary trees, store directed-edge partials,
scales and validity in indexed arrays, use fixed neighbor/dependency tables,
and invalidate/rebuild them iteratively inside compiled code. Preserve traversal
order, normalization order, zero branches, mixture semantics, work counts,
source ownership, and fallbacks. Test arbitrary updates against the existing
Python cache before timing whole fits/searches. Avoid retaining both sets of
large working buffers. This attacks the measured bottleneck rather than removing
independent numerical acceptance checks.

Run `benchmark`, `check`, `scalar`, `fixed`, and `profile_search` as modules in this
package from the repository root. Benchmarks must run without concurrent CPU-heavy
jobs. The experimental differential tests live here rather than in the production
suite, because the candidate is not shipped.

## Validation-script isolation

An initial default-backend run reported 2,190 passes and one failure: the
branch-retry test unexpectedly bypassed SciPy. The experimental directory's
`profile.py` could shadow Python's standard module during test execution and
set backend environment variables at import time. Renaming it to
`profile_search.py` resolved the reproducer (23 affected/experimental tests
passed); profiling now also has an explicit main guard. This was a validation
harness defect, not evidence for changing optimizer acceptance criteria.

The clean default-backend rerun passed **2,191 tests**: 2,173 inference tests
and 18 experimental differential cases, with one intentional alien-tree skip
and three warnings (131.09 seconds). See `regressions.json`.
