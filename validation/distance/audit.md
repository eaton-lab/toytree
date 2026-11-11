# Distance method audit

The original 18 exported functions retain their return containers. The 2026-10-20 update adds a scalar quartet method, aligns MSI to normalize=False, and validates Boolean comparison switches. Every function has module and bound-object access. All are read-only: no topology, length, metadata, indexing, or cached-height mutation. Node-returning methods return original Node references; arrays/tables are new results. Arbitrary annotations are not used as implicit weights. Node methods support rooted/unrooted trees, polytomies, unary nodes, and small trees. Tree comparisons exclude root stems; topology comparisons deduplicate repeated splits.

Tests below are in `tests/distance/test_distance_audit.py` and `test_tree_dist.py`; external evidence is limited to the saved ape fixture described in [README](README.md).

| Method | Return / ordering | Inputs and limitations | Evidence | Tutorial |
|---|---|---|---|---|
| `get_node_path` | Tuple / iterator of original Nodes, ordered and endpoint-inclusive | Exactly one node per endpoint; no length requirement | `test_node_graph_oracle, test_ambiguous_endpoints` | `distance-node` |
| `iter_node_path` | Tuple / iterator of original Nodes, ordered and endpoint-inclusive | Exactly one node per endpoint; no length requirement | `test_node_graph_oracle, test_ambiguous_endpoints` | `distance-node` |
| `get_node_distance` | Scalar length or edge count | Exactly one endpoint each; validate only connecting weighted edges | `test_node_graph_oracle, test_ambiguous_endpoints, test_bad_lengths` | `distance-node` |
| `get_node_distance_matrix` | Array / DataFrame; node-index order; tip names and internal index labels | Finite nonnegative nonroot lengths unless topology_only; quadratic storage | `test_node_graph_oracle` | `distance-matrices` |
| `get_internal_node_distance_matrix` | Array / DataFrame; node-index order; tip names and internal index labels | Finite nonnegative nonroot lengths unless topology_only; quadratic storage | `test_node_graph_oracle` | `distance-matrices` |
| `get_tip_distance_matrix` | Array / DataFrame; node-index order; tip names and internal index labels | Finite nonnegative nonroot lengths unless topology_only; quadratic storage | `test_node_graph_oracle` | `distance-matrices` |
| `get_descendant_dists` | Node→distance dict / iterator, preorder including start at zero | None selects root; validate traversed lengths only; edge-count option | `test_node_graph_oracle, test_bad_lengths` | `distance-descendants` |
| `iter_descendant_dists` | Node→distance dict / iterator, preorder including start at zero | None selects root; validate traversed lengths only; edge-count option | `test_node_graph_oracle, test_bad_lengths` | `distance-descendants` |
| `get_farthest_node` | Original Node / distance; lowest-index tie | Whole-tree or descendant traversal; no all-pairs matrix | `test_node_graph_oracle, test_bad_lengths` | `distance-descendants` |
| `get_farthest_node_distance` | Original Node / distance; lowest-index tie | Whole-tree or descendant traversal; no all-pairs matrix | `test_node_graph_oracle, test_bad_lengths` | `distance-descendants` |
| `get_treedist_rf` | Scalar; normalize=False | Identical unique tips; canonical unrooted internal splits; lengths ignored | `test_all_five_tip_binary_pairs, test_empty_splits_and_unmatched, test_bruteforce_split_matching` | `distance-rf` |
| `get_treedist_rfi` | Scalar; normalize=False | Identical unique tips; canonical unrooted internal splits; lengths ignored | `test_all_five_tip_binary_pairs, test_empty_splits_and_unmatched, test_bruteforce_split_matching` | `distance-rf` |
| `get_treedist_rfg_ms` | Scalar; normalize=False | Identical unique tips; canonical unrooted internal splits; lengths ignored; binary topology only; normalize=True rejected | `test_all_five_tip_binary_pairs, test_empty_splits_and_unmatched, test_bruteforce_split_matching` | `distance-generalized` |
| `get_treedist_rfg_msi` | Scalar; normalize=False | Identical unique tips; canonical unrooted internal splits; lengths ignored | `test_all_five_tip_binary_pairs, test_empty_splits_and_unmatched, test_bruteforce_split_matching` | `distance-generalized` |
| `get_treedist_rfg_spi` | Scalar; normalize=False | Identical unique tips; canonical unrooted internal splits; lengths ignored | `test_all_five_tip_binary_pairs, test_empty_splits_and_unmatched, test_bruteforce_split_matching` | `distance-generalized` |
| `get_treedist_rfg_mci` | Scalar; normalize=False | Identical unique tips; canonical unrooted internal splits; lengths ignored | `test_all_five_tip_binary_pairs, test_empty_splits_and_unmatched, test_bruteforce_split_matching` | `distance-generalized` |
| `get_treedist_kf_branch_score` | Float, Euclidean norm of split-length differences | Identical unique tips; finite nonnegative nonroot lengths; checked sums/norm; terminal splits included | `test_branch_score_root_and_unary, existing definition checks, ape fixture` | `distance-branch-score` |
| `get_treedist_quartets` | Series retaining seven count keys and nine scores | Identical unique tips; unresolved accepted; NaN undefined ratios; O(n choose 4) | `test_quartet_counts_and_formulas, test_small_quartets` | `distance-quartets` |
| `get_treedist_quartet` | Float for one named score | Same quartet definitions and undefined ratios as the Series interface | `test_single_quartet_parity, test_bad_quartet_metric_does_not_enumerate` | `distance-quartets` |

## Compatibility helpers

- `tree.distance.get_trees_mutual_clust_info_dist(other, normalize=False)` retains its MCI delegation and input validation; prefer `get_treedist_rfg_mci` in tutorials.
- `tree.distance.get_trees_mutual_clust_info_dist_from_biparts(biparts1, biparts2, normalize=False)` uses both explicit collections, without accidentally substituting the bound tree for one collection. Its module helper signature is unchanged. Split sides must be nonempty, disjoint, and describe the same universe. Empty collections are allowed. `test_matching_shapes_and_legacy_helpers` verifies binding.
- `tree_move_dists.py` contains unfinished, unexported routines. They are excluded from supported coverage and are not presented as working methods.

## Recorded signatures

- `get_node_path(tree: toytree.core.tree.ToyTree, node0: ~Query, node1: ~Query) -> Tuple[toytree.core.node.Node]`
- `iter_node_path(tree: toytree.core.tree.ToyTree, node0: ~Query, node1: ~Query) -> Iterator[toytree.core.node.Node]`
- `get_node_distance(tree: toytree.core.tree.ToyTree, node0: ~Query, node1: ~Query, topology_only: bool = False) -> float`
- `get_node_distance_matrix(tree: toytree.core.tree.ToyTree, topology_only: bool = False, df: bool = False) -> Union[<built-in function array>, pandas.core.frame.DataFrame]`
- `get_internal_node_distance_matrix(tree: toytree.core.tree.ToyTree, topology_only: bool = False, df: bool = False) -> Union[<built-in function array>, pandas.core.frame.DataFrame]`
- `get_tip_distance_matrix(tree: toytree.core.tree.ToyTree, topology_only: bool = False, df: bool = False) -> Union[<built-in function array>, pandas.core.frame.DataFrame]`
- `get_descendant_dists(tree: toytree.core.tree.ToyTree, node: ~Query = None, topology_only: bool = False) -> Dict[toytree.core.node.Node, float]`
- `iter_descendant_dists(tree: toytree.core.tree.ToyTree, node: ~Query = None, topology_only: bool = False) -> Iterator[Tuple[toytree.core.node.Node, float]]`
- `get_farthest_node(tree: toytree.core.tree.ToyTree, node: ~Query, topology_only: bool = False, descendants_only: bool = False) -> toytree.core.node.Node`
- `get_farthest_node_distance(tree: toytree.core.tree.ToyTree, node: ~Query = None, topology_only: bool = False, descendants_only: bool = False) -> float`
- `get_treedist_rf(tree1: toytree.core.tree.ToyTree, tree2: toytree.core.tree.ToyTree, normalize: bool = False) -> int | float`
- `get_treedist_rfi(tree1: toytree.core.tree.ToyTree, tree2: toytree.core.tree.ToyTree, normalize: bool = False) -> float`
- `get_treedist_rfg_ms(tree1: toytree.core.tree.ToyTree, tree2: toytree.core.tree.ToyTree, normalize: bool = False) -> float`
- `get_treedist_rfg_msi(tree1: toytree.core.tree.ToyTree, tree2: toytree.core.tree.ToyTree, normalize: bool = False) -> float`
- `get_treedist_rfg_spi(tree1: toytree.core.tree.ToyTree, tree2: toytree.core.tree.ToyTree, normalize: bool = False) -> float`
- `get_treedist_rfg_mci(tree1: toytree.core.tree.ToyTree, tree2: toytree.core.tree.ToyTree, normalize: bool = False) -> float`
- `get_treedist_kf_branch_score(tree1: toytree.core.tree.ToyTree, tree2: toytree.core.tree.ToyTree) -> float`
- `get_treedist_quartets(tree1: toytree.core.tree.ToyTree, tree2: toytree.core.tree.ToyTree, similarity: bool = False) -> pandas.core.series.Series`

- `get_treedist_quartet(tree1: ToyTree, tree2: ToyTree, metric: str = "symmetric_difference", similarity: bool = False) -> float`
