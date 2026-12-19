# Compiled fixed-edge verification cache

The prototype compiles the independent prefix/suffix traversal used to build
fixed-edge verification flanks. It preserves positive-state probes, scaled
arithmetic, and the separate full-pruning route for observable groups spanning
multiple stored edges. Scratch storage is bounded by maximum node degree and
pattern count; returned category factors own their arrays.

Fifteen tests cover binary, ladder, unary, star and singleton trees under
constant, gamma and invariant mixtures, including unknown observations and root
stems. Cache factors and probe likelihoods agree with the original implementation.

The separate constructor benchmark reports 65–71% reductions. Complete searches
(one warm-up, three alternating measured pairs, one thread, CPU 2) improve 4.1%
for 100-tip HKY and 5.2% for 300-tip HKY. The 100-tip GTR+gamma difference is a
0.3% slowdown, effectively neutral at this scale. All 18 measured searches
complete, have identical final likelihoods, recover the generating topology,
and pass independent NumPy rescoring. This is not a phangorn parity measurement.

`reference.py` freezes the pre-integration cache. `complete.json` and
`summary.json` retain results. Integration and broad regression status are
recorded in the parent development-status file.
