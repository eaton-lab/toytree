# Modification-method audit

Audit of all 40 public exports, October 2026. Signatures below are inspected from the implementation. Each row links to executable tutorial sources. `inplace` defaults to false; transactional composite edits can replace Node identities. Failed-operation evidence is strongest for the explicit cases in `test_mod_hardening.py`, not a claim about every possible callback or custom feature.

| Method and callable interface | Inputs / structure | Return / mutation | Distance behavior | Metadata | Tutorial / tests |
|---|---|---|---|---|---|
| `add_child_node` (module and tree.mod) | Valid selectors, finite insertion lengths; independent donor | tree; copy/inplace | Splits existing edge or adds branches; optional graft rescaling | Copied donor independent; new splits need new evidence | [mod-add](../../docs/src/mod-add.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `add_internal_node` (module and tree.mod) | Valid selectors, finite insertion lengths; independent donor | tree; copy/inplace | Splits existing edge or adds branches; optional graft rescaling | Copied donor independent; new splits need new evidence | [mod-add](../../docs/src/mod-add.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `add_internal_node_and_child` (module and tree.mod) | Valid selectors, finite insertion lengths; independent donor | tree; copy/inplace | Splits existing edge or adds branches; optional graft rescaling | Copied donor independent; new splits need new evidence | [mod-add](../../docs/src/mod-add.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `add_internal_node_and_subtree` (module and tree.mod) | Valid selectors, finite insertion lengths; independent donor | tree; copy/inplace | Splits existing edge or adds branches; optional graft rescaling | Copied donor independent; new splits need new evidence | [mod-add](../../docs/src/mod-add.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `add_sister_node` (module and tree.mod) | Valid selectors, finite insertion lengths; independent donor | tree; copy/inplace | Splits existing edge or adds branches; optional graft rescaling | Copied donor independent; new splits need new evidence | [mod-add](../../docs/src/mod-add.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `bisect` (module and tree.mod) | Named selectors; cannot remove all tips | two independent trees | Paths summed where promised; subtree stems retained | Removed nodes lose their annotations | [mod-prune](../../docs/src/mod-prune.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `collapse_nodes` (module and tree.mod) | Selectors or thresholds; merge callbacks must return descendant tips | tree; copy/inplace | Suppressed edges may join paths; collapse can shorten distances | Support on joined edges requires reassessment | [mod-collapse](../../docs/src/mod-collapse.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `drop_tips` (module and tree.mod) | Named selectors; cannot remove all tips | tree; copy/inplace | Paths summed where promised; subtree stems retained | Removed nodes lose their annotations | [mod-prune](../../docs/src/mod-prune.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `edges_extend_tips_to_align` (module and tree.mod) | Finite nonnegative targets; feasible heights; nonzero scale source | tree; copy/inplace | Scale all paths, assign feasible heights, or extend tips | Non-length features retained; not recomputed | [mod-edges](../../docs/src/mod-edges.ipynb); `test_mod_hardening.py` |
| `edges_make_ultrametric` (module and tree.mod) | Rooted additive tree, feasible calibrations; explicit categories/lambda where required | tree or full fit dictionary; input preserved | Estimates ages/rates on fixed topology; calibration units define time | Do not interpret old distance annotations as fitted times | [make-ultrametric](../../docs/src/make-ultrametric.ipynb); `test_make_ultrametric_api.py; test_pl_*.py` |
| `edges_make_ultrametric_clock` (module and tree.mod) | Rooted additive tree, feasible calibrations; explicit categories/lambda where required | tree or full fit dictionary; input preserved | Estimates ages/rates on fixed topology; calibration units define time | Do not interpret old distance annotations as fitted times | [mod-clock](../../docs/src/mod-clock.ipynb); `test_make_ultrametric_api.py; test_pl_*.py` |
| `edges_make_ultrametric_correlated` (module and tree.mod) | Rooted additive tree, feasible calibrations; explicit categories/lambda where required | tree or full fit dictionary; input preserved | Estimates ages/rates on fixed topology; calibration units define time | Do not interpret old distance annotations as fitted times | [mod-correlated](../../docs/src/mod-correlated.ipynb); `test_make_ultrametric_api.py; test_pl_*.py` |
| `edges_make_ultrametric_discrete` (module and tree.mod) | Rooted additive tree, feasible calibrations; explicit categories/lambda where required | tree or full fit dictionary; input preserved | Estimates ages/rates on fixed topology; calibration units define time | Do not interpret old distance annotations as fitted times | [mod-discrete](../../docs/src/mod-discrete.ipynb); `test_make_ultrametric_api.py; test_pl_*.py` |
| `edges_make_ultrametric_relaxed` (module and tree.mod) | Rooted additive tree, feasible calibrations; explicit categories/lambda where required | tree or full fit dictionary; input preserved | Estimates ages/rates on fixed topology; calibration units define time | Do not interpret old distance annotations as fitted times | [mod-uncorrelated](../../docs/src/mod-uncorrelated.ipynb); `test_make_ultrametric_api.py; test_pl_*.py` |
| `edges_make_ultrametric_uncorrelated_lognormal` (module and tree.mod) | Rooted additive tree, feasible calibrations; explicit categories/lambda where required | tree or full fit dictionary; input preserved | Estimates ages/rates on fixed topology; calibration units define time | Do not interpret old distance annotations as fitted times | [mod-uncorrelated](../../docs/src/mod-uncorrelated.ipynb); `test_make_ultrametric_api.py; test_pl_*.py` |
| `edges_multiplier` (module and tree.mod) | Finite lengths; 0<prop<1, root=False; alpha>0 | tree; copy/inplace | Slide internal heights; Gamma global scale with mean one | Features retained; not recomputed | [mod-perturb](../../docs/src/mod-perturb.ipynb); `test_mod_hardening.py` |
| `edges_scale_to_root_height` (module and tree.mod) | Finite nonnegative targets; feasible heights; nonzero scale source | tree; copy/inplace | Scale all paths, assign feasible heights, or extend tips | Non-length features retained; not recomputed | [mod-edges](../../docs/src/mod-edges.ipynb); `test_mod_hardening.py` |
| `edges_set_node_heights` (module and tree.mod) | Finite nonnegative targets; feasible heights; nonzero scale source | tree; copy/inplace | Scale all paths, assign feasible heights, or extend tips | Non-length features retained; not recomputed | [mod-edges](../../docs/src/mod-edges.ipynb); `test_mod_hardening.py` |
| `edges_slider` (module and tree.mod) | Finite lengths; 0<prop<1, root=False; alpha>0 | tree; copy/inplace | Slide internal heights; Gamma global scale with mean one | Features retained; not recomputed | [mod-perturb](../../docs/src/mod-perturb.ipynb); `test_mod_hardening.py` |
| `extract_subtree` (module and tree.mod) | Named selectors; Boolean include_stem | independent subtree | Clade lengths unchanged; stem omitted unless include_stem=True | Removed nodes lose their annotations | [mod-prune](../../docs/src/mod-prune.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `iter_nni_n` (module and tree.mod) | Binary tree with >=4 uniquely named tips for positive moves | iterator of independent trees | Changes splits and distances; exact neighborhoods deduplicated | Reevaluate support on altered splits | [mod-rearrange](../../docs/src/mod-rearrange.ipynb); `test_tree_move.py; test_mod_hardening.py; test_rearrangement_audit.py` |
| `iter_spr_n` (module and tree.mod) | Binary tree with >=4 uniquely named tips for positive moves | iterator of independent trees | Changes splits and distances; exact neighborhoods deduplicated | Reevaluate support on altered splits | [mod-rearrange](../../docs/src/mod-rearrange.ipynb); `test_tree_move.py; test_mod_hardening.py; test_rearrangement_audit.py` |
| `ladderize` (module and tree.mod) | Node selectors; any shape | tree; copy/inplace | Lengths and splits unchanged; child order changes | Node features retained | [mod-order](../../docs/src/mod-order.ipynb); `test_mod_topo.py` |
| `merge_nodes` (module and tree.mod) | Selectors or thresholds; merge callbacks must return descendant tips | tree; copy/inplace | Suppressed edges may join paths; collapse can shorten distances | Support on joined edges requires reassessment | [mod-collapse](../../docs/src/mod-collapse.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `move_nni` (module only) | Binary tree with >=4 uniquely named tips for positive moves | tree; copy/inplace | Changes splits and distances; exact neighborhoods deduplicated | Reevaluate support on altered splits | [mod-rearrange](../../docs/src/mod-rearrange.ipynb); `test_tree_move.py; test_mod_hardening.py; test_rearrangement_audit.py` |
| `move_nni_n` (module and tree.mod) | Binary tree with >=4 uniquely named tips for positive moves | tree; copy/inplace | Changes splits and distances; exact neighborhoods deduplicated | Reevaluate support on altered splits | [mod-rearrange](../../docs/src/mod-rearrange.ipynb); `test_tree_move.py; test_mod_hardening.py; test_rearrangement_audit.py` |
| `move_spr` (module only) | Binary tree with >=4 uniquely named tips for positive moves | tree; copy/inplace | Changes splits and distances; exact neighborhoods deduplicated | Reevaluate support on altered splits | [mod-rearrange](../../docs/src/mod-rearrange.ipynb); `test_tree_move.py; test_mod_hardening.py; test_rearrangement_audit.py` |
| `move_spr_n` (module and tree.mod) | Binary tree with >=4 uniquely named tips for positive moves | tree; copy/inplace | Changes splits and distances; exact neighborhoods deduplicated | Reevaluate support on altered splits | [mod-rearrange](../../docs/src/mod-rearrange.ipynb); `test_tree_move.py; test_mod_hardening.py; test_rearrangement_audit.py` |
| `prune` (module and tree.mod) | Named selectors; Boolean include_stem | tree; copy/inplace | Retained paths summed with preserve_dists; returned root stem optional | Removed nodes lose their annotations | [mod-prune](../../docs/src/mod-prune.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `remove_nodes` (module and tree.mod) | Selectors or thresholds; merge callbacks must return descendant tips | tree; copy/inplace | Suppressed edges may join paths; collapse can shorten distances | Support on joined edges requires reassessment | [mod-collapse](../../docs/src/mod-collapse.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `remove_unary_nodes` (module and tree.mod) | Selectors or thresholds; merge callbacks must return descendant tips | tree; copy/inplace | Suppressed edges may join paths; collapse can shorten distances | Support on joined edges requires reassessment | [mod-collapse](../../docs/src/mod-collapse.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `resolve_node` (module and tree.mod) | Polytomies; disjoint resolution groups; nonnegative new lengths | tree; copy/inplace | New internal branches; random resolutions are not inferred relationships | New support is supplied, not estimated | [mod-resolve](../../docs/src/mod-resolve.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `resolve_polytomies` (module and tree.mod) | Polytomies; disjoint resolution groups; nonnegative new lengths | tree; copy/inplace | New internal branches; random resolutions are not inferred relationships | New support is supplied, not estimated | [mod-resolve](../../docs/src/mod-resolve.ipynb); `test_mod_hardening.py; test_mod_topo.py` |
| `root` (module and tree.mod) | See rooting audit: outgroup, lengths, or species reconciliation | tree; copy/inplace | Underlying unrooted splits and tip distances retained | Registered edge features; see rooting branch-data tutorial | [mod](../../docs/src/mod.ipynb); `test_rooting_hardening.py; test_root_unroot.py; test_root_on_minimal_dlc.py` |
| `root_on_balanced_midpoint` (module and tree.mod) | See rooting audit: outgroup, lengths, or species reconciliation | tree; copy/inplace | Underlying unrooted splits and tip distances retained | Registered edge features; see rooting branch-data tutorial | [mod-rooting-midpoint](../../docs/src/mod-rooting-midpoint.ipynb); `test_rooting_hardening.py; test_root_unroot.py; test_root_on_minimal_dlc.py` |
| `root_on_midpoint` (module and tree.mod) | See rooting audit: outgroup, lengths, or species reconciliation | tree; copy/inplace | Underlying unrooted splits and tip distances retained | Registered edge features; see rooting branch-data tutorial | [mod-rooting-midpoint](../../docs/src/mod-rooting-midpoint.ipynb); `test_rooting_hardening.py; test_root_unroot.py; test_root_on_minimal_dlc.py` |
| `root_on_minimal_ancestor_deviation` (module and tree.mod) | See rooting audit: outgroup, lengths, or species reconciliation | tree; copy/inplace; optional stats tuple | Underlying unrooted splits and tip distances retained | Registered edge features; see rooting branch-data tutorial | [mod-rooting-mad](../../docs/src/mod-rooting-mad.ipynb); `test_rooting_hardening.py; test_root_unroot.py; test_root_on_minimal_dlc.py` |
| `root_on_minimal_dlc` (module and tree.mod) | See rooting audit: outgroup, lengths, or species reconciliation | tree; copy/inplace; optional stats tuple | Underlying unrooted splits and tip distances retained | Registered edge features; see rooting branch-data tutorial | [mod-rooting-dlc](../../docs/src/mod-rooting-dlc.ipynb); `test_rooting_hardening.py; test_root_unroot.py; test_root_on_minimal_dlc.py` |
| `rotate_node` (module and tree.mod) | Node selectors; any shape | tree; copy/inplace | Lengths and splits unchanged; child order changes | Node features retained | [mod-order](../../docs/src/mod-order.ipynb); `test_mod_topo.py` |
| `unroot` (module and tree.mod) | See rooting audit: outgroup, lengths, or species reconciliation | tree; copy/inplace | Underlying unrooted splits and tip distances retained | Registered edge features; see rooting branch-data tutorial | [mod-rearrange](../../docs/src/mod-rearrange.ipynb); `test_rooting_hardening.py; test_root_unroot.py; test_root_on_minimal_dlc.py` |

## Callable signatures

```python
add_child_node(tree: toytree.core.tree.ToyTree, *query: ~Query, name: Optional[str] = None, dist: Optional[float] = None, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
add_internal_node(tree: toytree.core.tree.ToyTree, *query: ~Query, dist: Optional[float] = None, name: Optional[str] = None, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
add_internal_node_and_child(tree: toytree.core.tree.ToyTree, *query: ~Query, name: Optional[str] = None, dist: Optional[float] = None, parent_dist: Optional[float] = None, parent_name: Optional[str] = None, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
add_internal_node_and_subtree(tree: toytree.core.tree.ToyTree, *query: ~Query, subtree: toytree.core.tree.ToyTree, subtree_stem_dist: Optional[float] = None, subtree_rescale: bool = False, parent_dist: Optional[float] = None, parent_name: Optional[str] = None, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
add_sister_node(tree: toytree.core.tree.ToyTree, *query: ~Query, name: Optional[str] = None, dist: Optional[float] = None, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
bisect(tree: toytree.core.tree.ToyTree, *query: ~Query, reroot: bool = False, dist_partition: float = 1.0) -> Tuple[toytree.core.tree.ToyTree, toytree.core.tree.ToyTree]
```
```python
collapse_nodes(tree: toytree.core.tree.ToyTree, *query: ~Query, min_dist: float = 1e-06, min_support: float = 0, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
drop_tips(tree: toytree.core.tree.ToyTree, *query: ~Query, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
edges_extend_tips_to_align(tree: ~ToyTree, inplace: bool = False) -> ~ToyTree
```
```python
edges_make_ultrametric(tree: 'ToyTree', method: "Literal['clock', 'discrete', 'relaxed', 'uncorrelated_lognormal', 'correlated']", calibrations: 'dict[int, Any] | None' = None, ncategories: 'int | None' = None, lam: 'float | None' = None, full: 'bool' = False, inplace: 'bool' = False, max_iter: 'int' = 100000, max_fun: 'int' = 100000, max_refine: 'int' = 20, nstarts: 'int | None' = None, ncores: 'int' = 1, seed: 'int | None' = None)
```
```python
edges_make_ultrametric_clock(tree: toytree.core.tree.ToyTree, calibrations: Optional[Dict[int, Tuple[float, float]]] = None, full: bool = False, inplace: bool = False, max_iter: int = 100000, max_fun: int = 100000, max_refine: int = 20, nstarts: int = 1, ncores: int = 1, seed: int | None = None) -> Union[toytree.core.tree.ToyTree, dict[str, Any]]
```
```python
edges_make_ultrametric_correlated(tree: toytree.core.tree.ToyTree, lam: float, calibrations: Optional[Dict[int, Tuple[float, float]]] = None, full: bool = False, inplace: bool = False, max_iter: int = 100000, max_fun: int = 100000, max_refine: int = 20, nstarts: int = 4, ncores: int = 1, seed: int | None = None) -> Union[toytree.core.tree.ToyTree, dict[str, Any]]
```
```python
edges_make_ultrametric_discrete(tree: toytree.core.tree.ToyTree, ncategories: int, calibrations: Optional[Dict[int, Tuple[float, float]]] = None, full: bool = False, inplace: bool = False, max_iter: int = 100000.0, max_fun: int = 100000.0, max_refine: int = 20, nstarts: int = 8, ncores: int = 1, seed: int | None = None) -> Union[toytree.core.tree.ToyTree, dict[str, Any]]
```
```python
edges_make_ultrametric_relaxed(tree: toytree.core.tree.ToyTree, lam: float, calibrations: Optional[Dict[int, Tuple[float, float]]] = None, full: bool = False, inplace: bool = False, max_iter: int = 100000, max_fun: int = 100000, max_refine: int = 20, nstarts: int = 1, ncores: int = 1, seed: int | None = None) -> Union[toytree.core.tree.ToyTree, dict[str, Any]]
```
```python
edges_make_ultrametric_uncorrelated_lognormal(tree: toytree.core.tree.ToyTree, lam: float, calibrations: Optional[Dict[int, Tuple[float, float]]] = None, full: bool = False, inplace: bool = False, max_iter: int = 100000, max_fun: int = 100000, max_refine: int = 20, nstarts: int = 4, ncores: int = 1, seed: int | None = None) -> Union[toytree.core.tree.ToyTree, dict[str, Any]]
```
```python
edges_multiplier(tree: ~ToyTree, alpha: float = 3.0, inplace: bool = False, seed: Optional[int] = None) -> ~ToyTree
```
```python
edges_scale_to_root_height(tree: ~ToyTree, treeheight: float = 1.0, include_stem: bool = False, inplace: bool = False) -> ~ToyTree
```
```python
edges_set_node_heights(tree: ~ToyTree, data: Dict[~Query, float], inplace: bool = False) -> ~ToyTree
```
```python
edges_slider(tree: ~ToyTree, prop: float = 0.999, seed: Optional[int] = None, inplace: bool = False, root: bool = False) -> ~ToyTree
```
```python
extract_subtree(tree: toytree.core.tree.ToyTree, *query: ~Query, include_stem: bool = False) -> toytree.core.tree.ToyTree
```
```python
iter_nni_n(tree: toytree.core.tree.ToyTree, n: int = 1, *, order: Literal['random', 'sorted'] = 'random', seed: int | None = None) -> Iterator[toytree.core.tree.ToyTree]
```
```python
iter_spr_n(tree: toytree.core.tree.ToyTree, n: int = 1, *, order: Literal['random', 'sorted'] = 'random', seed: int | None = None) -> Iterator[toytree.core.tree.ToyTree]
```
```python
ladderize(tree: toytree.core.tree.ToyTree, direction: bool = False, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
merge_nodes(tree: toytree.core.tree.ToyTree, merge_method: Union[Callable, str] = 'name', selection_method: Callable = <built-in function min>, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
move_nni(tree: toytree.core.tree.ToyTree, edge: int | str | toytree.core.node.Node | list[int | str | toytree.core.node.Node] | tuple[int | str | toytree.core.node.Node, ...] | None = None, seed: Optional[int] = None, inplace: bool = False, *, name: str = '') -> toytree.core.tree.ToyTree
```
```python
move_nni_n(tree: toytree.core.tree.ToyTree, n: int = 1, *, seed: int | None = None, mode: Literal['walk', 'sample'] = 'walk', inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
move_spr(tree: toytree.core.tree.ToyTree, seed: Optional[int] = None, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
move_spr_n(tree: toytree.core.tree.ToyTree, n: int = 1, *, seed: int | None = None, mode: Literal['walk', 'sample'] = 'walk', inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
prune(tree: toytree.core.tree.ToyTree, *query: ~Query, preserve_dists: bool = True, require_root: bool = False, inplace: bool = False, include_stem: bool = False) -> toytree.core.tree.ToyTree
```
```python
remove_nodes(tree: toytree.core.tree.ToyTree, *query: ~Query, preserve_dists: bool = True, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
remove_unary_nodes(tree: toytree.core.tree.ToyTree, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
resolve_node(tree: toytree.core.tree.ToyTree, *query: ~Query, splits: Sequence[Sequence[~Query]], dist: float = 1.0, support: float = nan, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
resolve_polytomies(tree: toytree.core.tree.ToyTree, *query: ~Query, dist: float = 1e-06, support: float = nan, recursive: bool = True, seed: Optional[int] = None, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
root(tree: toytree.core.tree.ToyTree, *query: ~Query, root_dist: Optional[float] = None, edge_features: Optional[Sequence[str]] = None, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
root_on_balanced_midpoint(tree: toytree.core.tree.ToyTree, inplace: bool = False, edge_features: Optional[Sequence[str]] = None, tolerance: float = 1e-06) -> toytree.core.tree.ToyTree
```
```python
root_on_midpoint(tree: toytree.core.tree.ToyTree, inplace: bool = False, edge_features: Optional[Sequence[str]] = None) -> toytree.core.tree.ToyTree
```
```python
root_on_minimal_ancestor_deviation(tree: toytree.core.tree.ToyTree, *query: ~Query, inplace: bool = False, return_stats: bool = False, min_dist: float = 1e-12, edge_features: Optional[Sequence[str]] = None) -> Union[toytree.core.tree.ToyTree, tuple[toytree.core.tree.ToyTree, Dict[str, float]]]
```
```python
root_on_minimal_dlc(tree: toytree.core.tree.ToyTree, species_tree: toytree.core.tree.ToyTree, imap: Optional[Dict[str, str]] = None, *, inplace: bool = False, return_stats: bool = False, store_scores: bool = False, weight_duplications: float = 3.0, weight_losses: float = 1.0, weight_coalescences: float = 0.0, edge_features: Optional[Sequence[str]] = None) -> Union[toytree.core.tree.ToyTree, tuple[toytree.core.tree.ToyTree, Dict[str, object]]]
```
```python
rotate_node(tree: toytree.core.tree.ToyTree, *query: ~Query, inplace: bool = False) -> toytree.core.tree.ToyTree
```
```python
unroot(tree: toytree.core.tree.ToyTree, inplace: bool = False) -> toytree.core.tree.ToyTree
```
