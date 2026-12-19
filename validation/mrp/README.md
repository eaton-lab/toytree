# Unrooted MRP supertree validation

This implementation provides matrix encoding, exact binary parsimony scores,
and bounded heuristic search with guided starts, a ratchet, and sampled SPR. It is not a general
parsimony search engine, and it does not certify global optimality or infer
branch lengths/support.

## Encoding and scoring

`get_mrp_matrix` uses the union of source taxa and nullable Int8 characters.
Columns `(source, split)` retain zero-based source/character provenance. An
informative unrooted split has at least two sampled taxa on each side. The
lexically first side is 0; the other is 1. Unsampled taxa are unknown, not a
third state and not an observed zero. Source roots, lengths, and support are
ignored. Split duplication across a binary root or unary chain is suppressed
within each source. Repeated source trees still contribute repeated evidence.

The encoder is checked against hand-written expected matrices, rerootings,
child-order changes, unary chains, and missing taxa. Candidate scoring compresses
identical/complementary patterns with multiplicity weights. Larger/resolved
source trees contribute more characters; per-tree weight normalization is not
implemented.

Scoring reuses PCM's private Sankoff kernel with unknown tip states allowed to
take either state at zero tip cost. Public PCM validation still requires complete
traits, so existing CI/RI behavior is unchanged. Hard polytomies are scored
exactly, without selecting a favorable binary resolution.

Two independent checks validate this kernel:

- Enumerate every ancestral and unknown-tip binary assignment on small fixed
  trees. All 81 four-tip patterns over `{0, 1, unknown}` are checked individually
  on a star and two binary root representations, as well as in a batched matrix.
- Compare against **phangorn 2.12.1** on all **105 unrooted binary six-taxon
  topologies**. The hand-written six-character matrix contains missing tips,
  repeats, complements, a constant character, and an entirely unknown character.
  All 105 total scores agree exactly. Reference generation does not call
  ToyTree's matrix encoder or scorer.

`reference.R` and `generate_references.py` generate the saved `references.json`.
Normal tests read the fixture and do not require R.

## Search and ambiguity

Search uses compact integer graphs and split bitsets; it constructs ToyTrees only
for retained output. Two directional Sankoff passes score an NNI neighborhood
without rescoring each complete candidate. Tests independently compare candidate
keys, graph structure, and original scores against the PCM scorer, including all
243 five-tip patterns over binary/unknown states and randomly sampled SPR moves.

Defaults use ten randomized greedy stepwise-addition starts, two ratchet rounds,
and 32 sampled SPR proposals after each restored NNI descent. Ratchet weights
add a binomial sample of each compressed pattern's original multiplicity, with
probability 0.25 per original character. Original weights determine every saved
winner. No complete SPR or TBR search is claimed. Random starts and NNI-only
search remain available through public controls.

The 50,000 default budget counts candidate-score cache misses, including partial
stepwise trees and recomputation after eviction. Remaining evaluations are split
among remaining starts; guided construction reserves half for later search.
Pattern-vector cache storage is bounded at 32 MiB (excluding key/object overhead).
`max_time` is a soft search deadline; encoding and output construction are outside
it, and one complete candidate is always scored. Time-limited runs need not be
bitwise reproducible. Evaluation-budget runs with a fixed seed are reproducible.

`full=True` retains existing result keys and adds elapsed time, cache hits,
original-score improvement history, and tied-set truncation diagnostics.
`max_trees=100` caps retained ties, with deterministic split-key ordering. The
encountered-key count includes unretained ties; keys themselves are still stored.
Per-start completion means all requested phases finished. Move counts cover
completed descents and may omit moves in an interrupted descent. Winners from an
incomplete neighborhood need not themselves be local optima. Ties are not an
exhaustive set of optima or a confidence distribution.

Returned trees use length one on every nonroot edge, zero on the root stem, and
NaN support. Draw them with `use_edge_lengths=False`. These lengths contain no
estimated biological information.

No informative characters returns an unresolved star on the full taxon union.
Otherwise, absent-from-all-characters taxa and disconnected informative coverage
are rejected. Connected coverage alone does not establish identifiable
relationships: a one-taxon-overlap example passes coverage checks while retaining
multiple tied best trees. Input trees and features are never modified.

Tests also cover random-generator seeds, deterministic replay, malformed inputs,
arbitrary tip names, duplicate sources, invalid budgets, partial-neighborhood
stopping, source preservation, and parent–child consistency. Equal-weight
conflicting quartets have two tied minima; repeating one source breaks that tie.
A compatible six-taxon example reaches the independently enumerated global
minimum of six and reconstructs the generating unrooted topology.

## First-pass exhaustive recovery study

`study.py` creates 20 six-taxon datasets (seeds 0–19), each with a full source
and four overlapping, conflicting source trees. For each dataset, scoring all
105 independently enumerated topologies establishes the true optimum. Search
uses the same seed with either one or ten starts and the default 10,000-score
budget.

| Starts | Datasets attaining global optimum | Maximum score gap |
| --- | ---: | ---: |
| 1 | 10 / 20 | 5 |
| 10 | 19 / 20 | 1 |

Thus multiple starts help in this study, but even ten completed starts can miss
the optimum. This is a measured limitation of the first NNI-only baseline,
not evidence of a scoring error. `results.json` records each result, the number
of optimal topologies, evaluation counts, score gaps, and timings. No claim is
made that MRP estimates the true species tree or that this test suite represents
all empirical missing-data patterns.

## First-pass practical benchmark

Five source trees, seed 52, three search starts (seed 13), and a global budget of
2,000 distinct scores were tested on this development machine:

| Taxa | Characters | Evaluations | Completed starts | Seconds | Stopping reason |
| --- | ---: | ---: | ---: | ---: | --- |
| 10 | 23 | 207 | 3 | 0.23 | NNI local optima |
| 20 | 61 | 1556 | 3 | 3.82 | NNI local optima |
| 30 | 99 | 2000 | 1 | 9.37 | Evaluation budget |

These preserved baseline measurements describe the original search. Rooted MRP,
TBR, bootstrap inference, and support weighting remain deferred. Quartet MaxCut
remains experimental and unexported.

## Second-pass results

On the same 20 exhaustively scored datasets, the new defaults attain the global
optimum in **19/20** one-start runs and **20/20** ten-start runs. This establishes
success on these small tests, not universal recovery. `second_pass_exact.json`
contains every objective gap.

A repeated 30-taxon comparison with ten starts found:

| Implementation | Score (lower is better) | Seconds | Completed starts |
| --- | ---: | ---: | ---: |
| Original, 10,000 evaluations | 283 | 61.57 | 9 |
| Compact random NNI | 288 | 0.92 | 10 |
| New defaults | 251 | 2.51 | 10 |

`baseline_comparison.json` records evaluations too. These are different seeded
search trajectories and budgets, not a claim of identical search work or a known
large-tree optimum. They demonstrate the removal of copying/hashing overhead
and an improved result on this dataset. The higher default budget is inexpensive
on this example; it is still insufficient to guarantee convergence at any size.

`second_pass.py` compares random NNI, guided NNI, and guided ratchet/SPR with
identical source and start seeds at 30, 60, 100, and 200 taxa. Each gets three
starts, a 100,000-score cap, and a five-second ceiling; fast completed runs stop
early rather than filling the ceiling. `second_pass_results.json` records actual
elapsed time, score, and completion. Guided starts improve the sampled results,
but ratchet/SPR is not uniformly more efficient. At 200 taxa no variant completes
a start within this short ceiling. The clock may stop guided construction early,
so even runs sharing a seed can differ before the escape phases. These are
single-dataset development measurements, not scalability or superiority claims.

## Reproduction and regressions

From the repository root with the development environment:

```sh
python validation/mrp/generate_references.py  # requires R/phangorn
python validation/mrp/study.py  # frozen first-pass search
python validation/mrp/exact_second_pass.py
python validation/mrp/second_pass.py
PYTHONPATH=. python validation/mrp/compare_baseline.py
python -m pytest tests/infer tests/pcm/test_parsimony_indices.py tests/mod/test_rearrangement_audit.py tests/mod/test_mod_hardening.py tests/cli/test_consensus_cli.py -q
python docs/nb_to_md.py infer-mrp
zensical build
```

The focused regression suite passes **397 tests**, with the existing alien-tree
module skip and expected parsimony deprecation warnings. It includes public PCM
parsimony validation, rearrangement hardening, consensus, and consensus CLI tests.
The canonical tutorial is executed and saved under `docs/src/infer-mrp.ipynb`.
Documentation builds successfully; source and conflict figures were inspected at
desktop and narrow widths, including the nullable character matrix.

References: [Ragan (1992)](https://doi.org/10.1016/1055-7903(92)90035-F),
[phangorn supertree methods](https://klausvigo.github.io/phangorn/reference/superTree.html).
