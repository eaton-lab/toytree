# Sequence distances and fixed-topology branch-length fitting

The public methods `sequence_distance_matrix` and `fit_distance_tree` cover DNA
p-distance/JC69/K80 and unweighted least squares on a supplied topology. They do
not align sequences, infer likelihood trees, choose substitution models, or
estimate branch uncertainty. Existing NJ/BIONJ return types are unchanged.

## Sequence definitions and independent references

Only A/C/G/T observations count. Lowercase is normalized; standard ambiguous
IUPAC symbols, '-', '?', and '.' are missing. Unrecognized symbols are rejected.
Pairwise deletion uses the intersection of observed sites in each pair; complete
deletion uses sites observed in all rows. Missing bases are not resolved or
fractionally counted. Comparable-site counts include each diagonal's usable
sites; distance diagonals are zero even for a wholly missing row.

For transition fraction P and transversion fraction Q, p-distance is P+Q,
JC69 is `-3/4 log(1-4(P+Q)/3)`, and K80 is
`-1/2 log(1-2P-Q)-1/4 log(1-2Q)`. Exact integer-count comparisons detect the
saturation boundaries before stable logarithmic evaluation. Zero overlap and
saturation raise by default; optional NaNs come with one summary warning and
explicit invalid-pair reasons. Inference still requires a finite matrix.

`reference.R` was executed with **ape 5.8.1**. `references.json` contains six
matrices: three models under both deletion policies for a four-taxon alignment
with transitions, transversions, and incomplete sites. Every distance agrees
with `ape::dist.dna` to the test tolerance (rtol 1e-12, atol 1e-14). Independent
hand calculations additionally check counts, corrections, and saturation.
Ordinary tests read the saved fixture and do not require R.

These references verify the mathematical corrections and matched deletion
behavior, not biological adequacy for arbitrary sequences. Rate variation,
unequal base composition, alignment uncertainty, and missing-data mechanisms
can invalidate the models' assumptions.

## Fitting objective and identifiable parameters

The sparse design has one row per unordered tip pair and one column per unique
observable unrooted split. An entry is one if that pair traverses the split.
The objective is the unweighted squared residual norm. Shared columns from
binary drawing roots or unary chains are fitted as one sum. Existing nonnegative
length proportions allocate that sum; all-zero or signed originals receive
equal shares. The root stem and edges above the common ancestry of all tips
are unobservable and preserved. Zero fitted edges are never contracted.

Calculations use distances scaled by their maximum. LSMR solves unconstrained
least squares. If the unconstrained solution is negative and nonnegative
lengths were requested, SciPy's sparse bounded `lsq_linear` solver is used.
Convergence alone is insufficient: the implementation independently checks
stationarity or KKT feasibility/complementarity with tolerance 1e-9 on the
scaled objective gradient divided by pair count. Boundary solutions may be
small positive numbers rather than exact floating-point zeros. Estimates are
not clipped. The full result records solver status, iterations, optimality,
design size, residual diagnostics, and per-edge allocation information.

Independent tests enumerate all 8 active sets for a three-tip example and all
32 active sets for six noisy quartet examples. Each feasible face is solved
with dense NumPy least squares; its best objective agrees with the sparse
constrained result. The three-tip signed solution is checked against the
hand-derived lengths (-1, 2, 2). Graph-traversal path sums independently verify
recovery of additive distances, reordered labels, polytomies, unary chains,
root stems, and two-tip inputs. Tests also cover zero/extreme scales, unchanged
source data/features/indexing, read-only input, invalid options, and injected
solver failures/false convergence.

## Development benchmarks

`study.py` uses seed-17 unit trees, seed-52 symmetric Gaussian perturbations
(sd 0.1 before symmetrization), and both fitting constraints. Distances are
nonnegative with zero diagonal. Timing includes fitting, copying, and diagnostic
construction, but excludes distance generation. `OPENBLAS_NUM_THREADS=1` was
used. Versions and full records are saved in `results.json`.

| Tips | Pair rows × split columns | Nonzeros | Unconstrained seconds | Nonnegative seconds |
| --- | --- | ---: | ---: | ---: |
| 30 | 435 × 57 | 3,556 | 0.227 | 0.008 |
| 60 | 1,770 × 117 | 19,302 | 0.023 | 0.211 |
| 100 | 4,950 × 197 | 64,429 | 0.073 | 1.066 |
| 200 | 19,900 × 397 | 304,019 | 0.446 | 14.575 |

All fits converged and passed the independent optimality check. The first
30-tip call includes one-time initialization overhead. Nonnegative fitting
uses the unconstrained solution directly when it is already feasible. At
larger sizes some unconstrained estimates were negative; the constrained
objective was correspondingly larger. These single-machine, single-seed
measurements are not performance guarantees. Memory and time grow with the
number of pairs and path incidences; this is not a large-alignment benchmark.

## Reproduction and regressions

From the repository root in the development environment:

```sh
python validation/sequence_distance_fit/generate_references.py  # R and ape
OPENBLAS_NUM_THREADS=1 python validation/sequence_distance_fit/study.py
python -m pytest tests/infer/test_sequence_distance_fit.py -q
python -m pytest tests/infer tests/distance tests/core tests/mod/test_rooting_hardening.py tests/mod/test_root_unroot.py -q
python docs/nb_to_md.py infer-sequence-distances infer-distance-fit
zensical build
```

The broader run recorded **527 passed, one existing skip, and one pre-existing
failure**: `TestToyTreeNodeMethods.test_node_height` asks to place a tip above
its parent, which current height validation rejects. It does not exercise these
new APIs and was already recorded before this work. The new methods' 52 tests
all passed. Two expected parsimony deprecation warnings remain.

The tutorials demonstrate both a finite alignment-to-BIONJ-to-refit workflow
and intentionally undefined/signed edge cases. They are executed and saved;
neighbor-joining and BIONJ pages link to them. The documentation build passes,
and figures/tables were inspected at desktop and narrow widths.

References: [ape dist.dna](https://search.r-project.org/CRAN/refmans/ape/html/dist.dna.html),
[Kimura (1980)](https://doi.org/10.1007/BF01731581),
[SciPy bounded least squares](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.lsq_linear.html).

## F81, TN93, and partial IUPAC observations

The composition extension adds alignment-wide empirical frequencies (default),
`base_frequencies="pairwise"`, and supplied A/C/G/T proportions. Estimation follows
both deletion and ambiguity policies. Complete deletion may change any pair when
an unrelated row is added; independence from unrelated rows is tested under
pairwise deletion. Accepted supplied sum noise (absolute tolerance 1e-12) is
canonicalized to sum exactly to one; arbitrary counts are rejected.

F81 uses `-B log(1-p/B)`, with `B=1-sum(pi**2)`. TN93 separately counts AG and CT
transitions and transversions, using the stationary-frequency correction of
Tamura and Nei (1993). Both use stable `log1p` evaluation and explicit domains.
Monomorphic F81 frequencies and any zero TN93 frequency are invalid; no
pseudocounts are added. Missing comparisons and saturated corrections remain
explicit failures. Undefined empirical frequency entries are retained in the
per-pair report when NaN reporting is requested.

`composition_references.json` records four additional numerical reference cases
from **ape 5.8.1**, generated by `reference.R` and `generate_references.py`.
F81 and TN93 use the identical supplied vector `[0.4, 0.1, 0.2, 0.3]` in each
implementation, under pairwise and complete deletion. The six original
p/JC69/K80 cases remain unchanged. Ordinary tests read saved fixtures without R.

`tests/infer/test_sequence_composition.py` independently enumerates all 196
pairs of usable DNA/IUPAC codes. An additional short-alignment enumeration
checks accumulated expected mismatch counts. Tests cover fully missing codes,
frequency policies and their reported values, read-only inputs, domain failures,
symmetry, row permutations, and nested-model reductions. F81 with uniform
frequencies reduces to JC69; TN93 reduces to K80 when frequencies are uniform
**and** AG/CT transition proportions are equal.

Fractional observations use independent uniform draws over represented bases.
This is an expected-count convention, not likelihood marginalization, genotype
inference, or a measure of effective information. It deliberately gives R–R
one half expected mismatch off the diagonal. N, gaps, question marks, and dots
remain missing. No empirical accuracy advantage is claimed for this convention.

The regression run on 2026-10-09 covered inference, distance, core, and selected
rooting tests: 758 passed, one skipped, and the same unrelated existing
`TestToyTreeNodeMethods.test_node_height` failure described above. The focused composition suite contains 231 tests, including frequency reports
and subnormal positive-frequency handling.
The revised sequence tutorial was executed and saved, including its intentionally
invalid boundary examples.

The documentation build passed; the model table, frequency report, ambiguity
outputs, and comparison figure were reviewed at desktop and narrow widths.
