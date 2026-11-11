# Sequence workflow validation

The convenience function composes existing estimators; it does not introduce a
new distance formula, likelihood optimizer, or topology-search objective.
Component numerical reference records remain in `sequence_distance_fit`,
`sequence_likelihood`, `sequence_tree`, and `distance_inference`.

## Reproduce

```sh
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer/test_sequence_workflow.py -q
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer tests/distance tests/core \
  tests/mod/test_root_unroot.py tests/mod/test_rooting_hardening.py \
  tests/pcm/test_sim_discrete.py tests/pcm/test_sim_discrete_analytic.py -q
```

The 35 focused tests compare explicit component calls for both joining methods,
both distance procedures, and all three branch-length modes. They verify default
JC69 resolution, existing input representations, seeded resamples, unchanged
input data, unchanged primary topology/lengths after support mapping, and explicit
errors for managed or unused settings. Negative joining estimates are retained
and warned about; default length refinement fits nonnegative lengths rather than
clipping. A controlled failing fitter verifies that bootstrap reporting never
suppresses primary-fit failures.

Support counts are independently checked using public bipartition iteration.
A binary-root fixture verifies that duplicate representations of a split count
once per replicate. Absent splits get zero; no successful trees gives undefined
support. The all-failed integration test injects a deterministic bootstrap result
rather than relying on a lucky resample of a sparse alignment. Existing bootstrap
tests cover actual failed draws, error records, and conditional denominators.

The final broader regression run passed **1,020 tests**, with one intentional
alien-tree skip and the existing unrelated failure in
`TestToyTreeNodeMethods.test_node_height` (assigning a tip height above its
parent). All 35 workflow checks passed. No R fixtures are needed for composition:
the underlying component records retain independent numerical references.

## Documentation checks

The inference overview, workflow, and model/simulation tutorial organize existing
methods by task. Revised notebooks are self-contained and keep existing tutorial
URLs. Shared simulations use the named four-tip tree, JC69, 2,000 sites, and seed
21. The bootstrap tutorial deliberately uses 300 sites and a shorter internal
edge; the weaker signal illustrates support rather than guaranteeing recovery.
All 14 revised/new notebooks were executed and published with `docs/nb_to_md.py`.
The documentation build passed. Desktop (1,280 pixels) and narrow (640 pixels)
inspection checked navigation, decision/model tables, comparison figures, and
readable support annotations. Relative tutorial links were checked against
published pages.

The executed fixed-topology example improves log likelihood from -7340.472 to
-7183.829. Distance refitting reduces the simulated BIONJ RMSE from 0.001021 to
0.001009. These are didactic realizations, not comparative performance claims.

## Limits

Bootstrap frequencies are conditional on successful replicates if failures are
reported. They are not confidence probabilities or protection against alignment
and model errors. The primary topology remains the all-site joining estimate;
likelihood refinement optimizes only its lengths under an explicit fixed model.
No method or model is automatically selected by comparing residuals.
