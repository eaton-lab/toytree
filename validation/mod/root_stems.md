# Root stems and subtree extraction

The drawing tests check that displaying a stem does not change the tree or add
synthetic nodes. Independent coordinate checks cover its length, the radial
offset in circular layouts, root placement, annotation midpoints, and fitting
bounds. The cases include rectangular directions, full circles, narrow and
wrapped fans, hidden stems, translated baselines, zero-length crowns, and small
or multifurcating trees. Unrooted layouts omit stems.

Compatibility checks exercise short and full edge arrays, scalar and mapped
styles, explicit root masks, gradients, pies, legends, and stochastic histories.
Shared grids use a common numerical scale, and ruler domains include the stem.
The existing drawing and rooting suites run alongside these checks.

Subtree tests distinguish three independent choices: which root is retained,
whether its original incoming length is retained, and whether deleted internal
paths contribute to retained branch lengths. Both `prune` and `extract_subtree`
omit stems by default. `include_stem=True` retains only the returned root's
original incoming branch, not the sum of discarded ancestral branches. Tests
cover single-tip, clade, and original-root selections; module and bound calls;
copy and in-place pruning; and failures without mutation. `bisect` length
assignments remain unchanged.

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/drawing \
  tests/mod/test_mod_topo.py tests/mod/test_mod_hardening.py \
  tests/mod/test_subtree_stems.py tests/mod/test_tree_move.py \
  tests/mod/test_root_unroot.py tests/mod/test_rooting_hardening.py \
  tests/mod/test_root_by_minimal_ancestor_deviation.py \
  tests/mod/test_root_on_minimal_dlc.py -q
python docs/nb_to_md.py mod-prune drawing-options anno-add-edges \
  anno-add-edge-markers anno-add-edge-labels anno-add-edge-pie-markers
python -m zensical build -f mkdocs.yml
```

The test command passed **1,283 tests** on October 8, 2026. The six notebooks
executed successfully and their outputs were saved. Three were reexecuted after
the extraction defaults changed. Representative pruning figures were inspected
at desktop and narrow widths; full-circle and fan figures were also inspected.

These checks address geometry and data preservation, not rooting inference or
annotation collision avoidance. The separate alien-tree inference test module
is currently disabled by the repository and was skipped when invoked.
