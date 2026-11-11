# Persistent state-major partials

Development prototype. Store the four state columns contiguously throughout
a pruning context's lifetime, exposing the same node/pattern/state-shaped view
to existing consumers. Unlike the previous scratch-layout experiment, this does
not transpose-copy tip and internal arrays on each evaluation. Initial tips are
copied once. Existing category captures still own their arrays.

The prior positive-bound arithmetic and adaptive fallback are unchanged. Tests
cover fallback, mixtures, model and branch gradients, balanced and unbalanced
trees. Full evaluation benchmarks must include reverse traversal and mixture
captures; a forward-only improvement is not sufficient. Production is unchanged.

## Measured status

Twenty-one boundary/gradient checks passed. Likelihood-only time improved 38–43%, but full-gradient results ranged from a 44% gain to a 6% regression. Keep this experimental; explicit four-state vectors have more consistent gradient results.
