# Current recovery audit

All 24 current fast-search outputs completed without inference errors or timeouts
and passed independent NumPy rescoring. Reference outputs are frozen from the
previous standard/phangorn quality study, used for quality only, not new timings.

Current ToyTree has the same topology as the previous standard implementation
in 24/24 cases and phangorn in 23/24. No current likelihood is lower outside the
existing tolerance. Exact generating-tree recovery remains 20/24 for both ToyTree
implementations and 21/24 for phangorn. The previously documented short/missing
30-tip seed-29 case remains RF 2 for ToyTree versus 0 for phangorn, with a higher
ToyTree likelihood. This known finite-data distinction is not hidden or treated
as a new optimization regression.

`quality-summary.json` contains each comparison. The exact source and inputs
match the final primary panel; validation does not use old timings for speed
claims. The broad regression run also includes independent exhaustive quartet
and 15-topology joint-fit checks.
