# Distance validation

The distance audit combines independent mathematical checks with regression tests and a small recorded R comparison. It validates the implemented measurements, not the biological adequacy of a chosen metric or uncertainty in inferred trees.

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/distance tests/cli/test_distance*.py tests/mod/test_rooting_hardening.py tests/mod/test_root_unroot.py tests/enum/test_quartets.py tests/infer/test_neighbor_joining.py tests/infer/test_upgma.py -q
python validation/distance/check_reference.py
# Optional regeneration requires R and ape:
Rscript validation/distance/compare_ape.R > validation/distance/ape-reference.tsv
```

The 2026-10-20 CLI/API extension passed **207 focused distance and CLI tests**.
The affected distance/enumeration/modification/I/O/CLI suites plus neighbor-joining
and UPGMA integration tests passed **2,719 tests**, with one opt-in performance
test skipped and 13 existing scientific/deprecation warnings. The saved ape
comparison still passes. All three changed executable tutorials were rerun;
the overview's prose-only correction reused its verified outputs. Documentation
built successfully and the CLI guide check verified **366 links**.

The original 2026-10-09 audit passed 177 focused tests; its historical broader
run recorded an unrelated ultrametric documentation assertion. The current
broader suite above passes that assertion.

The saved reference was generated with **ape 5.8.1**. See [audit matrix](audit.md) for the method-by-method contracts.

## Evidence

- **Paths and matrices:** an independent undirected graph traversal checks every node pair, ordered paths, lengths, edge counts, descendant restrictions, farthest-node ties, and matrix blocks. Cases include single tips, small trees, polytomies, unary nodes, zero lengths, root stems, bad lengths and selectors. Input parent/child links, features, lengths and cached heights are unchanged.
- **RF:** independently delete edges and enumerate components to recover tip splits. All 225 ordered pairs among the 15 five-tip binary topologies are checked. Raw and normalized empty-set behavior and binary/star contrasts are tested.
- **Information:** small split probabilities and compatible joint-split probabilities are calculated from exact integer tree counts; the implementation uses log-space information. Tests include a 5,000-tip split and a 200-tip tree identity calculation. This does not benchmark large all-pairs matching workloads.
- **Generalized distances:** for three-split examples, enumerate all possible assignments independently of SciPy's optimizer. Separate exact-combinatoric checks support the information weights; MCI has hand-worked four-tip expected values in the existing tests. Pairwise symmetry and identity are checked across the five-tip topology set. Unequal split counts retain unmatched information; matching-split distance rejects unresolved topologies.
- **Quartets:** classify four-tip sets by the four-point criterion on independently traversed unit-edge graph distances. Check all nine score formulas, count partitions, rooting, resolved/conflicting/star combinations, and fewer-than-four-tip inputs. Undefined ratios remain NaN. Symmetric divergence uses its documented raw 0–2 dissimilarity scale, not an implicit unit normalization.
- **Branch score:** independent edge-deletion maps sum lengths belonging to the same split. Tests include terminal differences, unique internal splits, unary chains, summed basal lengths, rescaling, invalid lengths, and rerooting. Root stems and edges subtending every tip induce no split.
- **R reference actually run:** `ape::cophenetic` agrees for the saved weighted tip matrix; `ape::dist.topo(method="PH85")` agrees for raw RF on explicitly unrooted trees. `method="score"` agrees when corresponding terminal lengths are equal. ape's score routine excludes terminal contributions, so this comparison is deliberately limited; ToyTree includes terminal lengths and those are independently tested. `TreeDist` and `Quartet` were not installed and were not run. Their documentation informs definitions, not an external-agreement claim.

## CLI/API extension

- All RF-family public methods now default to raw distances; MSI changed from
  normalize=True to False. Switches accept Boolean scalars, not truthy strings.
- `get_treedist_quartet` provides one public scalar score; its results agree with
  the existing Series interface. Invalid names fail before enumeration.
- Branch score rejects overflowing basal/unary sums and overflowing norms, while
  stable finite calculations avoid overflow from squaring large lengths.
- The CLI adds branch-score and discovery, preserves standard JSON with null
  undefined scores and integer counts, and publishes complete results atomically.
- Exact CLI quartets have a 1,000,000 default budget. Boundary tests verify the
  pre-enumeration guard and explicit overrides without allocating huge arrays.
- Regressions cover shared URL/metadata/NEXUS parsing, stdin on either side,
  invalid option combinations, same-path output, serialization/publication failures,
  lazy file-based discovery, and every executable help example.

## Behavioral corrections

Ambiguous endpoint queries no longer silently pick a match. Farthest ties use lowest current index in both search modes; whole-tree searches avoid quadratic matrices. Invalid weighted edges and malformed taxon sets raise informative errors. RF/information normalization handles empty split sets; split information no longer overflows at 200 tips. RFI sums only the symmetric difference, preventing cancellation errors for identical large trees. Branch scores aggregate serial edges and the two root-adjacent edges by actual split ownership. Quartet divergence is no longer accidentally complemented twice; the raw dissimilarity is 0 for identical binary trees and 2 for fully conflicting four-tip trees. Counts R1/R2 mean resolved only in tree 1/tree 2. The legacy bound MCI-from-biparts helper now accepts two explicit split collections correctly.

## Limits and cost

Comparisons use the same unique nonempty tip names; no automatic intersection is performed. Topological measures ignore branch lengths, including zeros, so collapse unwanted relationships explicitly. A binary root can change unit-edge path counts while preserving weighted tip distances. Zero-length branches make weighted distances pseudometrics on represented nodes/trees. Not all quartet agreement criteria satisfy metric axioms on unresolved trees.

All-node matrices use quadratic storage; tip/internal methods now compute only their requested block. See the [node-distance hardening record](../node_distance/README.md) for contracts and measured costs. Generalized matching creates a split-pair table and solves an assignment problem. Quartet enumeration stores O(n choose 4) data. The audit makes no new scalability claim and does not expose unfinished NNI/SPR distance routines.

## Definitions

- [Robinson & Foulds (1981)](https://doi.org/10.1016/0025-5564(81)90043-2)
- [Smith (2020)](https://doi.org/10.1093/bioinformatics/btaa614)
- [TreeDist matching-split reference](https://ms609.github.io/TreeDist/reference/MatchingSplitDistance.html)
- [Quartet score definitions and primary references](https://ms609.github.io/Quartet/reference/SimilarityMetrics.html)
- [Kuhner & Felsenstein (1994)](https://doi.org/10.1093/oxfordjournals.molbev.a040126)
