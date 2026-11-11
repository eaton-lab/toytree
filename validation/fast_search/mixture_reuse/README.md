# Bounded mixture reuse and prepared positive-state probes

Development record only; public documentation remains on hold.

The integrated candidate reuses category buffers within a 128 MiB scratch
budget and avoids repeated forward passes when computing mixture gradients.
Fixed-edge verification retains positive-state calculations, preparing common
category scales once per active edge and retaining its log-space fallback.
Logical evaluation accounting is unchanged; physical block calls are separate.

`results/summary.json` records one full-case warm-up and three alternating
measured pairs per workload, in fresh single-threaded processes. Compared with
production already containing vector forward pruning, GTR+gamma searches at
100 and 500 tips improved 12.0% and 13.7%. HKY results ranged from 1.45% slower
to 3.46% faster. Peak process memory was essentially unchanged (within 0.5%).
All 30 measured searches completed, recovered the generating topology, and
passed independent NumPy rescoring. Final likelihoods were identical except
for a 1.16e-10 difference on the 500-tip GTR case.

The production source archive and experiment-source archive are bound to the
hashes in `results/implementation.json`. This is an optimization comparison,
not evidence of parity with phangorn. Fresh matched validation is required.

Focused integration tests cover partial block views, underflow, gradients,
category accounting on failure, and budgets too small for one pattern. The
unadopted compiled finite-difference experiment remains compared bit-for-bit
against its frozen original log-space probe; the new probe is independently
compared with that reference in `test_prepared_edge_probes.py`.
