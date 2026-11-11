# Positive-bound pruning prototype (not adopted)

The guarded kernel removes per-state tiny-value checks only when transition
entries and priors are at least 1e-16 and every parent has at most three
children. Its bound is documented in the kernel. All other inputs retain the
original adaptive kernel. This does not change scaling thresholds or tolerances.

Kernel measurements improved forward evaluations by 13–18%, but complete
searches did not consistently benefit. Three alternating measured pairs after
warm-up gave reductions of 4.06% (100 HKY), -2.74% (500 HKY), and 3.82%
(100 GTR+Gamma). All 18 runs completed with matching topologies and independent
NumPy likelihood checks. Final scores differ by at most 7.28e-12.

This prototype is not integrated. The larger-tree regression and limited overall
benefit do not justify adding a separate production path. The loop-layout
experiments build on the same safety guard for further evaluation.

Boundary tests cover balanced, ladder, and star trees, small/large/zero/tiny
branches, skewed priors, partial ambiguity, unknown sites, gamma and invariant
categories, and model gradients. The combined bounded/specialized/vector test
panel passed 63 cases.
