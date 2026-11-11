# Retained quartet transforms: complete-search validation

2026-10-12. Adopted in `_sequence_fast_local_numba.py` after clean-cache checks.
Each local coordinate update now recomputes only the transition and pendant
contribution that changed. Other pendant transforms remain valid. The central
transition is refreshed separately. Buffers belong to one local refinement, and
all original normalization, cancellation guards, scalar stopping rules, sweep
limits, actual-tree acceptance, and final certification remain in place.

## Matched complete searches

Empty isolated Numba cache, one complete warm-up, five alternating measured
pairs, one thread, CPU 2. The timer covers joint search; independent NumPy scoring
is outside it. `source-manifest.json` freezes the pre-adoption baseline and the
candidate source. `reference.py` preserves the previous refinement schedule.

| Dataset | Existing | Retained transforms | Reduction |
| --- | ---: | ---: | ---: |
| HKY, 100 tips, seed 17 | 3.62003 s | 3.39987 s | 6.08% |
| HKY, 300 tips, seed 17 | 11.61065 s | 10.43031 s | 10.17% |
| GTR + gamma, 100 tips, seed 17 | 17.56433 s | 16.46625 s | 6.25% |

All 30 measured searches complete, have RF zero against the generating tree,
and pass independent scoring. Paired proposal counts, refit counts, completion,
stop reasons, and errors agree. Paired likelihoods agree within 1e-8. Preserve
raw timing variability; do not combine these absolute times with another timing
session or multiply historical percentage improvements.

These are favorable starts. They do not establish the full parity or quality
panel, and this change alone does not close the phangorn gap.

## Regression checks

A fresh-cache focused suite passes 66 tests, including all nucleotide model
families and constant/gamma/invariant mixtures, ambiguity, zero/near-zero/long
branches, stale caches, failure accounting, rollback, and unchanged source trees.
Twelve new boundary comparisons also match the uncached coordinate schedule's
lengths, scores, evaluation counts, and sweep counts. No public API changed.

The complete inference/core/distance/I/O/random-tree/mod regression selection
passes **3,537 tests**, with one pre-existing alien-tree skip and the previously
recorded unrelated public-documentation assertion deselected. Four expected
warnings; 174.23 seconds. Tests use isolated compilation.
