# Cached fixed-model branch verification

`fit_sequence_tree` now caches unchanged subtree calculations during numerical
branch-length verification when substitution parameters and site-rate categories
are fixed. The optimizer, analytic gradient, tolerances, feasibility probes,
flatness tests, and final full-tree score are unchanged. Search benefits through
its existing full-refit calls. Public signatures and result keys are unchanged.
Joint substitution-parameter or gamma-shape estimation retains its previous path.

## Calculation and precision

For each category, a scaled postorder pruning pass supplies descendant partials.
A reverse traversal supplies outside partials using prefix/suffix products. A
trial incoming-edge length then needs only its transition matrix and the two
cached sides. Scale logs are retained, including impossible observations; no
probability is divided out. Categories are marginalized before pattern counts
are applied. Fully unknown patterns continue to contribute exactly zero.

Observable groups with multiple stored edges (a binary drawing root or serial
unary chain) deliberately use the original full-pruning calculation with the
original allocation fractions, even if the fitted sum reaches zero. An initial
experiment collapsed these groups onto one representative edge. Although
mathematically equivalent for these models, it changed rounding near 1e-8-length
branches by up to roughly 3e-7 in pattern log likelihoods. That approach was
removed, rather than weakening comparison tolerances. All other stored lengths,
root stems, names, features, topology, child order, and indexing remain untouched.

The cache stores about nine floats per pattern, category, and eligible edge
(two four-state partials and a scale log), plus traversal workspace. It is freed
after verification. This is a time/memory tradeoff, not a memory optimization.
`total_likelihood_evaluations` counts category evaluations, including cache
construction and cached trial scores; these evaluations now have different costs.

## Correctness checks

`tests/infer/test_sequence_edge.py` compares every trial pattern with full
pruning for JC69, K80, F81, HKY85, TN93, and GTR; homogeneous, four-category gamma,
and invariant-site mixtures; both ambiguity policies; zero and positive edges;
binary roots, multifurcations, unary chains, two tips, and a singleton.
Further tests cover 60-tip balanced/ladder trees, near-zero lengths, direct
ancestral-state enumeration, complete fitted trees/edge reports, zero-group
allocation, and intentional corruption of a cached derivative probe. The latter
must still fail independent gradient verification. No verification threshold
was relaxed. Inputs are checked for mutation.

The test-only `FullEdgeLikelihood` reconstructs the old full-pruning trial from
the original fixed allocation fractions. Complete fits and bounded searches
are compared with this reference as well as with the independent numerical
checks retained by the fitter.

## Reproduce the measurements

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python validation/sequence_search/edge_cache/benchmark.py
python validation/sequence_search/edge_cache/summarize.py
```

Run in the development environment, including pytest (the reference is imported
from the test module). Each measured call runs in a fresh subprocess after a
small full-fit warm-up; there are three repetitions per configuration, serial
execution, one numerical thread, and a 300-second timeout. Existing records are
reused; use a separate checkout/output directory for fresh measurements.
Versions are saved in `metadata.json`. Peak resident memory covers the entire
worker process, including imports and warm-up, rather than cache bytes alone.

The datasets reuse the earlier allocation study: 30 or 100 tips, 200 JC69 sites
simulated on a balanced tree (seed 17), and an independent random starting tree
(seed 117) with lengths 0.05. Gamma profiles fit a *fixed* alpha 0.7/four-category
mixture to the same observations to measure cost, not model recovery. Bounded
homogeneous searches allow one full NNI scan, at most three full refits, and two
rounds. These small-budget searches are not accuracy or convergence benchmarks.

## Results

See `summary.json` for medians and all paired numerical checks. The raw JSON
records retain lengths, likelihoods, topology identifiers, fitting diagnostics,
search stopping reasons, counts, warnings, elapsed time, and peak resident memory.

| Tips | Operation | Full pruning (s) | Cached (s) | Runtime reduction | Full / cached peak MiB |
| --- | --- | ---: | ---: | ---: | ---: |
| 30 | homogeneous | 0.453 | 0.232 | 48.7% | 104.3 / 105.1 |
| 30 | gamma | 2.460 | 1.541 | 37.4% | 104.7 / 107.6 |
| 30 | search | 1.385 | 0.930 | 32.9% | 106.8 / 107.2 |
| 100 | homogeneous | 5.257 | 2.503 | 52.4% | 109.1 / 109.5 |
| 100 | gamma | 25.352 | 12.727 | 49.8% | 109.2 / 117.9 |
| 100 | search | 12.723 | 6.536 | 48.6% | 115.3 / 115.5 |

All 36 measured calls finished within the limit. Across all 18 pairs, final scores and stored lengths were identical; topology, search counts, stopping reasons, and successful convergence also matched. The short searches stopped at their proposal budget in both implementations.


These are small-alignments measurements, not predictions for long alignments,
more categories, or arbitrary starting trees. Memory grows with the number of
unique patterns, not simply the number of alignment columns. The optimized
calculation is retained because complete operations improve, with the memory
cost reported explicitly.

## Regression and documentation checks

The full inference, core, distance, modification/rooting, random-tree, and I/O
run (`tests/infer tests/core tests/distance tests/mod tests/rtree tests/io`)
reported **2,420 passed, one skipped, one known unrelated failure** in 68.68 s.
The failure is
`test_public_docs_have_scoped_statuses_without_selector_claims`, which expects
"Compatibility only" in the time-tree overview; this change does not edit that
page. The skip is the intentionally disabled alien-tree module. The focused
cache tests independently reported **192 passed**. See `regressions.log` and
`probes.log`. Ruff passed for changed source, tests, and study scripts.

The fixed-topology and search notebooks were reexecuted and republished. Their
new prose links here and explains the scope and temporary-memory tradeoff.
Documentation was rebuilt and checked at 1280×920 and 430×880. The new GitHub
record link points to the intended repository path and is not live until these
local changes are published.

## Following stage

Joint model/topology estimation remains the next capability to plan: alternate
verified fixed-topology parameter estimation with bounded searches, retain a
monotone best score, and make all budgets and incomplete outcomes explicit.
The present optimization accelerates fixed-model refits; it does not change the
joint optimizer or establish that an alternating procedure reaches a global
optimum. Long-alignment cache memory and the optimizer itself remain relevant
performance constraints.
