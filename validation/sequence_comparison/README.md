# Fixed-topology sequence model comparison

`compare_sequence_models` independently fits a caller-supplied set of model
families on one supplied topology and alignment. It compares conventional AIC,
AICc, and BIC while retaining fitting diagnostics. This is conditional model
comparison, not topology inference or a model-adequacy test.

## Contract and counting

The default candidates are JC69, K80, F81, HKY85, TN93, and GTR. Appending `+G`
selects fitted discrete-gamma shape with a common, fixed category count (four by
default). Family names are case-insensitive; duplicate, unsupported, or unordered
candidate sets raise. Candidates start independently with equal base frequencies,
transition ratios two, and GTR exchangeabilities one; gamma shape starts at one
unless supplied. The existing fitter also tries a neutral model start. Numerical
bounds and optimizer controls are shared through an allowlisted `fit_kwargs`.

The fitted dimension is the sum of:

- One length per distinct observable unrooted split. Root stems and incoming
  edges above all tips contribute none. Binary-root halves and serial unary
  edges share one length sum. Zero estimates retain their nominal dimension.
- Substitution dimensions 0, 1, 3, 4, 5, and 8 for the six families respectively.
  Four estimated frequencies contribute three dimensions; GTR has five fitted
  exchangeability ratios relative to GT=1.
- One dimension for estimated gamma shape. Category rates and probabilities
  are not independently estimated.

The criterion sample size counts original columns with at least one usable
observation under the shared ambiguity policy. Repeated site patterns retain
their multiplicity. Fully unknown columns contribute zero likelihood and do not
inflate the penalty's sample size. They are removed before fitting to prevent
empty padding from relaxing per-site optimizer tolerances; zero-valued scores
are restored at the original positions in full fit results. Both original and nonempty column counts are
returned. Partially observed sites remain included; this convention is not an
estimate of their effective statistical information.

AIC is −2ℓ+2k, BIC is −2ℓ+k log(n), and AICc adds 2k(k+1)/(n−k−1) to AIC.
AICc is explicitly undefined when n≤k+1. An unavailable requested criterion
produces no best fit. Exact ties select the lexical model name independent of
input ordering, while the rank column reports tied ranks. Rows keep supplied
candidate order.

Malformed shared inputs raise before fitting. By default a failed candidate
raises; `on_error="record"` keeps its row, error, warnings and NaN criteria.
Failed fits cannot win. All failures still raise. Boundary and locally flat
successful fits remain ranked with explicit flags and a summary warning. A
complete comparison means every candidate fit succeeded, not that every
criterion is defined or every fit is biologically suitable.

## Independent reference

`reference.R` runs phangorn `modelTest` on a four-tip, 2,000-site HKY85+Gamma
simulation with estimated state frequencies, four conditional-mean gamma
categories, no invariant component, and no topology search. R model names JC,
HKY, TrN, and +G(4) map to ToyTree's JC69, HKY85, TN93, and +G. The saved fixture
records R 4.3.3, phangorn 2.12.1 and ape 5.8.1, observations and all twelve
reference rows. No ToyTree fit values are passed to the R optimizer.

All twelve parameter counts agree exactly. The largest observed absolute log
likelihood difference is 0.0000482; tests allow 0.0001 for likelihoods and 0.0002
for AIC/AICc/BIC. Native optimizers have different stopping behavior; this is a
numerical reference check, not a claim of identical optimization algorithms.
Both select HKY85+Gamma by AIC and BIC on this fixture. Ordinary tests consume
saved JSON and require no R installation. Previous independent derivative,
pruning, parameter and gamma validations remain applicable to the reused fitter.

## Tests and recovery

The new test module provides 58 passing cases covering all family
counts, gamma counts, independent explicit fits/rescoring, information-criterion
arithmetic, AICc denominator boundaries, candidate-order invariance, exact ties,
input ownership, root/unary/polytomy/two-tip counts, root-placement invariance,
missing/ambiguous sites, and explicit failure handling. Injected optimizer
failures test orchestration; independent real fits test numerical behavior.

`study.py` makes twelve comparisons: four generating families, each with seeds
12, 24, and 48 and 1,500 sites on the same four-tip topology. All 144 candidate
fits succeeded. Thirty candidate fits carried boundary flags; none carried
local-flatness flags. The flags and full candidate tables are saved, not removed
from the study.

| Generating family | AIC/AICc selections | BIC selections |
|---|---|---|
| JC69 | JC69 in 3/3 | JC69 in 3/3 |
| HKY85 | HKY85 in 3/3 | HKY85 in 3/3 |
| HKY85+Gamma | HKY85+Gamma in 3/3 | HKY85+Gamma in 3/3 |
| GTR+Gamma | GTR+Gamma in 3/3 | GTR+Gamma in 1/3; TN93+Gamma in 2/3 |

This small study illustrates both recovery and preference for a simpler model
at finite sequence length. It is not an accuracy estimate for empirical datasets
or a demonstration that one criterion is universally preferable. The topology
and generating families are supplied correctly, and sites are independent in
these simulations. Site dependence, systematic model mismatch, limited taxa,
missing observations, and a topology inferred from the same alignment introduce
additional limitations.

## Runtime and memory

`benchmark.py` measures complete twelve-candidate comparisons for 1,000-site
HKY85+Gamma alignments. Each size uses a fresh process for one excluded warm-up
and three measured repetitions. BLAS/OpenMP/MKL thread counts are one, with a
five-minute limit per process. All comparisons completed, with all candidate
fits successful. No tests, simulations, or notebook executions ran concurrently
with these timing measurements.

| Taxa | Median seconds | Maximum process RSS MiB |
|---:|---:|---:|
| 4 | 1.629 | 95.2 |
| 30 | 72.154 | 99.1 |

Timing excludes simulation and import/setup, whereas process peak RSS includes
both. All timed alignments are fully observed, so timings exclude filtering and
restoring empty columns. These modest workloads describe total comparison cost;
they do not claim large-tree scalability or a speed advantage over phangorn.
Gamma fitting, pattern diversity, initial lengths and optimization iterations
all affect cost. Choosing a relevant subset of candidates reduces the number
of complete fits. Raw tables, warnings, versions and thread settings are saved
in `benchmark.jsonl`; `environment.json` records the platform and source hashes.

## Regression and publication checks

The full inference, core, distance, random-tree and modification regression run
produced **1,984 passed, 1 skipped, and 1 known unrelated failure**; the output
is retained in `regressions.log`. The failure is in
`tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`,
which expects “Compatibility only” in the time-tree overview. The alien-tree
suite remains intentionally skipped pending redesign.

The new canonical tutorial was executed and saved, its numerical interpretation
checked against saved outputs, navigation and related-page links updated, and
documentation rebuilt. Tables and the right-facing, independent-scale figure
were inspected at 1280- and 700-pixel widths, plus the figure at 430 pixels.
At phone width, the existing documentation layout uses horizontal scrolling
for wide code blocks and scales figures to fit. No changes were made to the
existing fit, likelihood, workflow, or bootstrap API defaults.

## Reproduction

Run from the repository root in the development environment:

```sh
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer/test_sequence_comparison.py -q
OPENBLAS_NUM_THREADS=1 python validation/sequence_comparison/generate_references.py
OPENBLAS_NUM_THREADS=1 python validation/sequence_comparison/study.py
python validation/sequence_comparison/benchmark.py
python validation/sequence_comparison/summarize.py
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer tests/core tests/distance tests/rtree tests/mod -q
python docs/nb_to_md.py infer-sequence-comparison
zensical build
```

Reference regeneration requires R with phangorn and ape. Raw reference, study,
benchmark, and regression outputs are retained next to these scripts. See
[phangorn's modelTest documentation](https://klausvigo.github.io/phangorn/reference/modelTest.html)
and [ModelFinder](https://doi.org/10.1038/nmeth.4285) for related model-comparison
methods. ToyTree's present implementation remains deliberately limited to the
six supported reversible DNA families and optional discrete gamma.
