# Distance-based inference validation

NJ, BIONJ, and UPGMA accept validated, labeled distance matrices and return
ToyTrees. `distance_tree_diagnostics` compares observed distances with signed
path sums without adding root-stem length. Tests exercise numerical results,
structure, input preservation, and error behavior; successful execution alone
is not the acceptance criterion.

## Numerical contracts

Inputs are copied and scaled by their largest entry (one for an all-zero
matrix). Symmetry uses `rtol=1e-10, atol=1e-12` on that scaled matrix; diagonal
noise up to `1e-12` is accepted. Accepted symmetry noise is averaged and the
diagonal is zeroed. Negative input distances are rejected; triangle inequalities
are not required. Labels must be aligned, non-missing, nonempty, and unique after
string conversion. Duplicate-label fallback to integer names is intentionally
removed.

NJ/BIONJ retain negative estimates with one UserWarning or reject them with
`negative_edges="raise"`. No negative estimate is clipped. Exact-zero internal
edges contract even when another edge is negative. Inferred root stems are zero
and support remains unknown. UPGMA supports a singleton and two-tip inputs;
NJ/BIONJ require three tips. A contracted UPGMA root may be multifurcating:
`is_rooted()` then follows ToyTree's structural convention rather than the
hierarchy's time interpretation.

Tests include `a-b` / `i-3` name collisions, string-conversion collisions, missing
labels, malformed and asymmetric matrices, complex values, read-only arrays,
all-zero matrices, duplicate observations, signed limbs, and scales from 1e-250
to 1e300. An independent graph traversal checks path lengths. A hand-calculated
unequal-cluster case distinguishes UPGMA from WPGMA.

## Independent references

`generate_references.py` writes `references.json` using seed 531, **ape 5.8.1**
(`nj`, `bionj`) and **SciPy 1.14.0** (`linkage(method="average")`). It uses 12
symmetric seven-taxon matrices, including non-additive inputs. SciPy receives
condensed distances, and its cophenetic distances equal twice UPGMA merge ages.
Ordinary tests read the saved fixtures; they do not require R.

All 12 NJ topologies and path matrices agree with ape to floating-point error.
All 12 UPGMA path matrices agree with SciPy. All 12 BIONJ topologies agree with
ape; 11 path matrices agree within 2e-6 absolute plus 1e-7 relative tolerance,
allowing for ape BIONJ's single-precision calculations.

Fixture 7 is a documented exception for BIONJ **lengths**, not topology. At four
remaining clusters, complementary pairs have mathematically equal Q scores.
ToyTree ignores machine-roundoff differences and picks the first pair in lower
triangular active-index order. The merged cluster retains the larger original
index. ape's single-precision arithmetic and absolute Q comparison tolerance
select the other pair. Variance-weighted reduction then changes some lengths;
the maximum path discrepancy is about 0.08541225. This is not treated as a loose
numerical-tolerance pass. `audit_tie.py` and `tie-audit.json` reproduce the choice:

- Double precision joins `{d,f}` with `{c}`.
- Single precision joins `{b,e,g}` with `{a}`.

The first three joins agree. The test checks topology for this fixture and checks
lengths on the other 11; exact additive recovery and weight-boundary tests
provide further independent checks. BIONJ is not promised to reproduce every
implementation's tied branch estimates.

References: [Gascuel (1997)](https://pubmed.ncbi.nlm.nih.gov/9254330/),
[ape BIONJ](https://search.r-project.org/CRAN/refmans/ape/html/bionj.html),
[ape BIONJ source](https://github.com/emmanuelparadis/ape/blob/master/src/BIONJ.c),
and [SciPy linkage](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.linkage.html).

## Simulation study

`study.py` records 180 fits: 20 seeds × three scenarios × three estimators.
Ten-tip unit trees supply clocklike distances; independent lognormal edge
multipliers produce nonclocklike additive trees. Symmetric multiplicative
perturbations then produce imperfect distances. This is an algorithm study,
not a sequence simulation or proof of general statistical superiority.

| Scenario | Method | Mean RF | Mean RMSE |
| --- | --- | ---: | ---: |
| Clocklike | NJ | 0 | 1.39e-16 |
| Clocklike | BIONJ | 0 | 1.80e-16 |
| Clocklike | UPGMA | 0 | 3.42e-17 |
| Nonclocklike | NJ | 0 | 2.75e-16 |
| Nonclocklike | BIONJ | 0 | 2.74e-16 |
| Nonclocklike | UPGMA | 2.1 | 0.2132 |
| Perturbed | NJ | 1.1 | 0.1596 |
| Perturbed | BIONJ | 1.0 | 0.1623 |
| Perturbed | UPGMA | 2.8 | 0.2830 |

No negative lengths occurred in these 180 fits; dedicated fixtures test them.
Raw results, including warnings and negative counts, are in `results.json`.
Topology recovery and residual fit answer different questions. The small
BIONJ/NJ differences here do not establish a general advantage.

## Supported module boundaries

Public inference functions covered here are NJ, UPGMA, BIONJ, and diagnostics.
`consensus_tree` / `consensus_features` retain their separate consensus audit and
regressions. `consistency_and_retention_indices` remains a deprecated forwarding
interface to PCM, with compatibility tests.

MRP subsequently gained its own supported encoder and bounded inference interface;
see the [MRP validation record](../mrp/README.md).

Other research `infer/src` modules are source-only research or legacy code, not newly
supported package exports. In particular, `distance.py` is incomplete: its
JC69-named helper currently computes an uncorrected mismatch fraction, K2P is
unfinished, and other helpers are placeholders. They are not exposed as validated
sequence-distance estimators. Reconciliation, supertrees, likelihood inference,
WPGMA, missing-distance inference, and nonnegative edge refitting are outside
this change.

## Reproduce and regression status

From the repository root with the development environment:

```sh
python validation/distance_inference/generate_references.py
python validation/distance_inference/audit_tie.py
python validation/distance_inference/study.py
python -m pytest tests/infer -q
python -m pytest tests/infer tests/core tests/distance tests/mod/test_root*.py tests/cli/test_consensus_cli.py -q
python docs/nb_to_md.py infer-neighbor-joining infer-upgma infer-bionj
zensical build
```

The inference suite passes (155 tests; one pre-existing alien-tree module skip).
The final broader run passed 455 tests, with one pre-existing failure: `TestToyTreeNodeMethods.test_node_height` tries setting a
tip above its parent, which current height validation rejects. This task does not
change that behavior. Consensus and deprecated parsimony compatibility tests pass.

All three notebooks were executed and saved, documentation rebuilt, and figures
inspected at desktop and narrow widths. No root or branch-support inference is
implied by the drawings.
