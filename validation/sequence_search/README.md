# Bounded fixed-model sequence topology search

`search_sequence_tree` searches binary unrooted relationships with NNI while
holding the supplied stationary reversible nucleotide model and site-rate
mixture fixed. It is a local search with explicit work limits, not a guarantee
of maximum likelihood over all topologies. Existing inference methods and
defaults are unchanged.

The subsequent multi-start API, harder-start experiments, and full-neighbor
screening audit are documented in [MULTISTART.md](MULTISTART.md).

## Algorithm and interpretation

The initial topology is independently copied, its binary drawing root suppressed,
and all observable branch lengths fitted. Internal names, support, and custom
internal features are cleared; copied tip features remain. Results have no root
stem. Inputs are unchanged, but output indexing and ordering can change.

A cache stores scaled conditional likelihoods in both directions of every edge,
separately for each rate category and distinct pattern. An NNI candidate combines
four unchanged components across five variable lengths. Analytical local length
derivatives are checked against independent finite differences and feasible
optimality probes. Trial transition matrices are not retained across iterations.
A fresh cache is constructed after every accepted full-tree refit.

Every scan tries both alternatives around each internal edge in deterministic
index order. Locally improving proposals are considered in descending local
likelihood order, with stable enumeration-order ties. A complete pruning
calculation must match the local score. The first proposal that also improves
a full branch-length refit is accepted. Complete pruning checks that fitted
score again. This is not a comparison of all globally refitted neighbors;
locally unpromising proposals are not globally refitted.

`no_improving_nni` means a full scan found no improvement under this procedure.
`max_rounds` and `max_evaluations` identify exhausted work budgets;
`numerical_failure` returns the preceding verified fit with a recorded error.
An incomplete search warns even when only a tree is requested. Initial-fit
failures raise because no verified fallback exists. A partial scan can accept
an improvement; exactly enough budget for a complete nonimproving scan counts
as complete. Proposal budgets do not bound individual optimizer evaluations.

The implementation supports fixed homogeneous, discrete-gamma, and explicit
finite site-rate mixtures, including zero-rate categories. Fully unknown sites
are removed during fitting and restored as zero site scores. This prevents
unknown padding from changing per-site optimization tolerances. Binary starts
with at least four taxa are required; unary chains and polytomies are rejected.
The single-start method does not add substitution-parameter estimation, SPR,
support estimation, or topology-search integration into the bootstrap workflow.
The subsequent multi-start wrapper is documented separately.

## Numerical validation

`tests/infer/test_sequence_search.py` contains 64 tests covering:

- Both directions of every edge and both NNI alternatives, comparing with
  complete pruning under all six nucleotide models, both ambiguity policies,
  homogeneous rates, gamma rates, and a mixture containing a zero-rate category.
- Each analytical local derivative versus independently materialized full-tree
  finite differences; exact agreement of NNI topology sets with the separately
  implemented public rearrangement iterator.
- Zero, very short, and long edges on a 60-tip ladder; repeated and wholly
  unknown sites; fixed-model ownership, root handling, copied tip features,
  cleared internal data, and unchanged inputs.
- Deterministic search, monotonic accepted likelihoods, exhaustive quartet
  comparison, budgets, input rejection, and injected local, verification,
  initial-fit, and full-refit failures.
- All 15 unrooted five-tip topologies compared with independent phangorn
  branch-length fits, and search agreement with the best exhaustive score on
  that fixture. This particular agreement does not establish global optimality
  on other inputs.

`generate_reference.py` creates a 1,500-site HKY85 simulation (seed 37,
frequencies .3/.2/.2/.3, kappa 3), enumerates the 15 topologies, and invokes
`reference.R`. phangorn optimizes lengths with its supplied frequencies and
exchangeabilities held fixed; no ToyTree fitted lengths or scores initialize
its optimization. The fixture records R 4.3.3, phangorn 2.12.1, and ape 5.8.1.
The largest absolute log-likelihood difference was **0.0000123**; the test
allows 0.0001. Ordinary tests load saved data and require no R installation.
`summary.json` records every comparison.

`study.py` uses three seeds each at five and ten taxa with 1,000 sites and a
start one NNI away from the generating tree. All six completed, improved the
starting score, and recovered the generating topology without warnings.
These are deliberately modest local-recovery checks, not an unbiased accuracy
study across difficult trees, misspecified models, or distant starting points.

## Performance

`benchmark.py` runs one warm-up and three measured fresh processes per size,
using one BLAS/OpenMP thread and a five-minute timeout per process. Each process
simulates 1,000 JC69 sites on a balanced tree of height .4 (seed 42), starts one
NNI away, and allows five scans. All measured runs completed with one accepted
move and recovered the generating topology.

| Taxa | Median search time | Maximum process peak RSS |
|---|---:|---:|
| 4 | 0.297 s | 124.8 MiB |
| 10 | 0.883 s | 126.1 MiB |
| 30 | 3.710 s | 130.2 MiB |

At 30 taxa, 50 cached fixed-length local scores took 0.0184 seconds versus
0.2810 seconds for 50 standalone complete likelihood calls. The complete calls
include validation and pattern preparation; these are different scopes of work,
not a pure pruning-kernel comparison or an end-to-end speedup over another
search implementation. Cache setup and optimizers are included in search time,
but not in the cached-score loop. Process peak RSS includes Python, imports,
simulation, and both measurement paths, not only cache storage.

Memory grows with edges × distinct patterns × rate categories × four states.
These small benchmarks do not justify general claims for hundreds of taxa,
long alignments, gamma mixtures, or many search rounds. Raw timings, versions,
thread settings, stopping reasons, and warnings are in `benchmark.jsonl`.

## Reproduction and regressions

Run from the repository root with the development environment:

```bash
OPENBLAS_NUM_THREADS=1 python validation/sequence_search/generate_reference.py
OPENBLAS_NUM_THREADS=1 python validation/sequence_search/study.py
python validation/sequence_search/benchmark.py
OPENBLAS_NUM_THREADS=1 python validation/sequence_search/summarize.py
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer tests/core tests/distance tests/rtree tests/mod -q
```

The complete regression run recorded **2,048 passed, one skipped, and one
unrelated existing failure** (46.71 s). The failure is
`tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`,
which expects “Compatibility only” in the time-tree overview. The disabled
alien-tree suite is the skip. See `regressions.log`. The former node-height
failure is not present.

The canonical `infer-sequence-search.ipynb` is executed and published with
`docs/nb_to_md.py`; the inference chooser, fixed-topology tutorial, navigation,
and changelog link this addition. The subsequent harder-start study and current development recommendations are
recorded in [MULTISTART.md](MULTISTART.md).

The executed tutorial and rebuilt site were inspected at 1,280-, 700-, and
430-pixel widths. Figures stay within the page; long code, tables, and warning
lines use the existing horizontal scrolling. The budget warning and printed
status occupy separate cells. The example records three accepted moves and a
log-likelihood change from -6964.006 to -6654.414, with prose explaining the
zero internal lengths in the fitted starting tree and the arbitrary drawing root.

The subsequent [full-neighbor and perturbation stage](ESCAPE.md) adds optional
audits and bounded seeded searches from the best tree, with difficult-case
results and explicit total work limits.

The subsequent [work-allocation study](allocation/README.md) adds optional
per-attempt limits, compares restart strategies at matched total budgets on
30–100-tip cases, and profiles full branch-length refits.

## Cached fixed-model branch verification

The [edge-cache study](edge_cache/README.md) compares the original full-pruning
verification with cached single-edge probes. It records complete fits and bounded
searches at 30/100 tips, three fresh-process timing repetitions, peak memory,
identical paired numerical results, and the multi-edge precision fallback.

## Alternating topology and selected-model estimation

The [joint-search record](joint/README.md) checks independent component replay,
shared budgets, failure recovery, gamma updates, and exhaustive five-tip
comparisons. It retains incomplete ten/thirty-tip cases and distinguishes
coordinate completion from jointly refitted neighbor or global optimality.
