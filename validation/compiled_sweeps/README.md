# Compiled fixed-model coordinate sweeps

The optional `TOYTREE_BRANCH_BACKEND=coordinate` fitter now uses indexed arrays
for directional messages and compiles their dependency traversal, invalidation,
rebuilding, and whole branch-update sweep. Public APIs and default SciPy fitting
are unchanged. Eligibility remains unrooted binary trees with one stored edge per
identifiable group; rooted, unary and multifurcating trees retain the general fitter.

Each directed edge owns one partial-likelihood/scaling buffer. A separate validity
flag lets an update invalidate exactly its dependent directions; iterative stacks
avoid recursive traversal. Neighbor multiplication and preorder branch-update
orders are unchanged. Stored root stems remain unfitted. Transition calculations
retain the short-branch precision correction. The existing scalar Newton optimizer,
full-pruning convergence checks, derivative checks, fit verification and fallback
rules are unchanged. Only one directional cache is allocated in production.

## Measurements

Three alternating warmed repetitions, single-threaded numerical libraries:

| Fixed topology, 2,000 sites | Previous median | Compiled sweep median |
| --- | ---: | ---: |
| 30 taxa | 0.177 s | 0.160 s |
| 100 taxa | 0.675 s | 0.622 s |
| 300 taxa | 3.082 s | 2.829 s |

The 300-tip fit improved in all three pairs. The 100-tip results include one slower
compiled run (0.744 s), so the median is not a guaranteed improvement. A second
30-tip dataset initially showed a slower constant-rate fit; a nine-pair repeat
found medians 0.153 -> 0.137 s. Its four-category gamma fits changed from 0.597 to
0.570 s in the initial three-pair run. All raw runs are retained in `large-fixed.json`,
`fixed.json`, and `repeat.json`; compiler warm-up is excluded from timings.

Complete-search medians changed from 1.886 -> 1.795 s for woodmouse and
10.628 -> 10.645 s for the mammal workload. Thus no substantial complete-search
gain is demonstrated. All twelve endpoints preserve topology, likelihood within
1e-7, proposal/refit counts, stopping reasons, and audit flags. Woodmouse exhausts
its refit budget; mammals stop at a coordinate stall. Neither claims a global
optimum or phangorn speed parity.

Fresh-process peak memory for a warmed 300-tip fit was 402.9 -> 405.2 MiB.
Search-process peaks are separately recorded in `summary.json`, including the
higher 265.9 MiB woodmouse peak with the new backend versus 219.9 MiB before.
Process peaks include runtime/compiler allocations, not only working buffers;
this change does not demonstrate a general peak-memory reduction.

## Numerical checks

Twenty cache tests cover all six reversible models, constant and mixed rates,
partial ambiguity, unknown sites, zero/tiny lengths, balanced and deep ladder
topologies, and explicit transition failures. Whole sweeps produce exactly the
same lengths and scalar evaluation counts as the preceding Python cache. Arbitrary
edge updates reproduce both directed messages exactly, exposing stale caches.
Source trees remain unchanged. The existing 28 backend tests retain independent
full-tree verification, boundary, rejection, ownership and fallback checks.

`check_fixed.py` independently rescores all 18 large-fit endpoints with frozen
NumPy pruning (maximum difference 1.46e-11); before/after likelihoods agree exactly
on these inputs. `check.py` independently checks all twelve complete-search
endpoints. The separate small fixed-fit script requires identical lengths and
solver diagnostics between both candidates.

## Reproduction and limits

Run `benchmark`, `check`, `large`, `check_fixed`, `fixed`, and `repeat` as modules
under `validation.compiled_sweeps` from the repository root, with
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`. Run `memory before`
and `memory after` separately for process memory. Do not run CPU-heavy work
concurrently with timing. Search workers and large-fit repetitions have five-minute
limits. `reference.py` preserves the previous coordinate implementation with only
imports adjusted. Compilation/startup and likelihood parameter optimization remain
separate costs. Independent verification remains intentionally enabled.

## Regression and documentation checks

The accelerated inference, core, distance and rooting selection passed 2,684
tests. Default-backend inference passed 2,193 tests. Each has one intentional
alien-tree skip and three warnings. The focused sweep/backend selection passed
48 tests. Full command results are summarized in `regressions.json`; versions and
source hashes are recorded in `environment.json`.

The search tutorial received a prose-only update; existing executed examples were
preserved. Documentation rebuilt successfully, and the revised paragraph was
visually inspected at desktop and 620-pixel widths.

## Next bottlenecks

A fresh warmed mammal-search profile is retained in `profile.txt` and
`search.prof`, with its endpoint in `endpoint.json`. In this diagnostic run,
1,946 full-pruning category evaluations consumed 2.67 seconds cumulatively;
272 local NNI fits consumed 2.59 seconds; and 394 compiled branch sweeps consumed
1.81 seconds. These timings overlap with callers and must not be added as disjoint
fractions. The profile is not a replacement for the paired timing measurements.

The next stage should target full-pruning execution and local NNI fitting, measuring
kernel and orchestration costs separately. Reducing independent correctness checks
is not justified by these measurements. Model-parameter fitting also remains a
material cost (2.24 seconds across three fits in this profile).
