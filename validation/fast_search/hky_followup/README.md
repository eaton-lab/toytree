# HKY follow-up development

The prior practical-parity goal is complete and its results remain historical.
This follow-up targets the remaining HKY gap without changing public docs.

The current 300-tip seed-29 profile (`hky300-warm.*`) attributes most runtime to
local NNI refinement and global pruning. It contains 1782 local refinements,
135 global forward calls and 37 reverse calls. Profile times are diagnostic,
not matched benchmarks. The first `hky300.*` run includes additional compiler
work and must not be used as a warmed timing.

First candidate: portable four-output vector reverse propagation plus batched
model-score contractions. These preserve the search schedule, edge summation
order, bounds and verification requirements. The experiment patches private
kernels only; the experiment was not adopted after complete-search measurements.

Use independent boundary/gradient tests, then one full warm-up and three
alternating pairs at 100, 300 and 500 tips in fresh processes. Record all scores,
completion, source hashes and failed cases. Run no competing measurements.

## Kernel-combination outcome

252 boundary/gradient tests passed. Complete searches retained identical scores,
but median runtime changes were -0.5%, +1.1%, and +0.4% for 100/300/500 tips.
The vector-reverse/batched-score combination is not retained: those differences
do not justify additional implementation complexity.

## Completed follow-up

Four candidates were evaluated using full-search measurements:

| Candidate | Outcome |
|---|---|
| Vector reverse plus batched model scores | Negligible mixed changes; not retained. |
| Compiled finite-difference verification | -0.8% to +0.6% across controls; not retained. |
| Local Fisher proposals | 7.6% and 3.2% HKY gains, but a 2.5% regression at 300 tips; not retained. |
| One-to-one edge mapping | Retained: roughly 2–3% HKY gains in most measurements, with timing variability. |

See `../hky_verification/`, `../hky_fisher/`, and
`../hky_index_mapping/` for source-bound records, rejected prototypes, and
limitations. The mapping panel contains 42 measured outputs; an additional
five-pair confirmation contains ten. All mapping comparisons retained exact
trees, model parameters and scores. Broad regressions: 4,177 passed, one
skipped, one deselected. No public documentation was changed. Paused after
finishing this task at the user's request.
