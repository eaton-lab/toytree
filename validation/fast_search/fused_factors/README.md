# Reused flank buffers and fused spectral preparation

Accepted implementation: omit the unused opposite-pair calculation for pendant
coordinates, reuse private scratch buffers between coordinates, and project the
prepared flanks in the same pattern pass. Scalar product and addition order,
normalization, coordinate order, optimizer, rollback, and tolerances are retained.

Twelve boundary tests compare against the preceding implementation with exact
length, score, evaluation-count, status, and sweep equality, plus independent
whole-tree likelihood checks. The complete-search benchmark has one warm-up and
three alternating measured pairs on each of four workloads; every result is
complete and independently rescored, and final likelihoods match exactly.
Median savings are 5.18%, 6.04%, and 3.13% on the 100/300/500-tip HKY cases and
1.43% on 100-tip GTR+gamma. See `summary.json`; individual timings are noisy.

The source archive and manifest capture the measured baseline and prototype.
`reference.py` retains the preceding preparation algorithm. Integration selects
the equivalent code in `_sequence_fast_local_numba.py`; public interfaces and
scientific assumptions are unchanged. This does not establish phangorn parity.
