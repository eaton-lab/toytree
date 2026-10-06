# Fixed-threshold Brownian liability pruning

> Research archive: these engines now live outside the installed package in
> [`research/threshold`](research/threshold/README.md). This report retains the
> original outcomes and provenance. See the [current supported fitter](README-threshold.md).


**Follow-up:** [adaptive integration](README-threshold-adaptive.md) now resolves
49/50 reference, frozen, scaling, and held-out cases within explicit budgets.
The results below preserve the original fixed-grid milestone. The shared
research notebook has been expanded to demonstrate both methods.

This milestone implements a private deterministic likelihood and ancestral
integration engine in
[`_threshold_pruning.py`](research/threshold/_threshold_pruning.py).
It establishes a numerical foundation for considering a future sampler that
marginalizes liabilities. It does not replace the public threshold MCMC method,
estimate thresholds, or add a backend dependency.

The executed [research notebook](threshold-pruning.ipynb) starts with a drawing of
the observed tree, explains the numerical controls, and compares ancestral
liability densities. It uses private interfaces and is intentionally outside
the public documentation navigation.

## Statistical target

For a fixed tree, Brownian diffusion one, and ordered cutpoints, an observed
category restricts a node's liability to a half-open interval. The likelihood
is the probability of all those interval observations, integrating unobserved
liabilities. The root is either fixed at the supplied liability or integrated
against the existing proper Normal prior. This is an observed-data likelihood;
it is distinct from the joint latent density reported by the MCMC machinery.
There is no threshold-prior contribution when the cutpoints are held fixed.

The model retains the existing contracts: labeled identity alignment, declared
category order, missing observations marginalized without imputation, and
observed internal categories included. Exactly zero edges share one liability;
positive edges keep their original durations. Conflicting observations on a
zero-connected group are rejected by the shared model constructor.

Ancestral category tuples follow the recorded `state_labels`. Liability means,
standard deviations, and density grids describe uncertainty conditional on
the supplied tree, cutpoints, diffusion, and root settings. They do not include
uncertainty in estimated model parameters. Terminal categories are integrated
analytically; this prototype reconstructs internal nodes, not missing terminal
liability densities. A fixed root is represented as a point mass rather than a
continuous density. Original nodes connected by zero edges share a posterior.

## Numerical method

Each terminal observation contributes its analytic Normal interval probability
given its parent. Internal upward messages integrate the product of child
messages against a Brownian transition density. Downward messages integrate
the root prior and evidence outside each clade. Their product with the clade
message gives the ancestral marginal density. This is numerical tree pruning
in the sense of [Hiscott et al. (2016)](#references).

Internal integrals use Gauss–Legendre rules, split at every cutpoint and
intersected with any observed category. All message products and integrals use
log arithmetic. Gaussian calculations standardize liabilities before squaring,
including the moment calculation, to avoid overflow in representable extreme
branch/liability units. Transitions are evaluated in bounded matrix blocks;
no dense all-node covariance or cache of every edge's transition matrix is
constructed.

If there are `n` internal groups and at most `M` quadrature points per group,
the dominant work is O(n M²). Array storage is O(n M + block_size M).
`order` counts points per cut-delimited interval, so it is not the total number
of points at a node. `max_points` is an explicit per-group budget; an excessive
request raises an error rather than silently coarsening the integration.
These controls bound individual grids and temporary matrices, not the total
memory of an arbitrarily large tree.

## What passing the diagnostics means

One finite evaluation has `stable=None`. The refinement wrapper compares
successive resolutions within each finite domain and then compares domains at
the largest resolution. Its default gates are:

| Quantity | Criterion |
| --- | --- |
| Log likelihood | Absolute change ≤ 10⁻⁶ |
| Every ancestral category probability | Absolute change ≤ 10⁻⁶ |
| Every ancestral liability mean and SD | Change / prior marginal SD ≤ 10⁻⁵ |
| Brownian transition mass | Maximum absolute error ≤ 10⁻⁶ |
| Marginal log normalization residual | Absolute value ≤ 10⁻¹⁰ |
| Evidence-scaled prior-tail proxy | ≤ 10⁻⁶ |

The last two resolutions must pass in **every** requested domain. The last two
domains must also agree. The transition-mass gate independently compares
numerical integration of a constant against the exact Normal interval mass at
all parent grid points. This deliberately includes extreme, low-posterior-mass
points. It is a conservative resolution check. The engine never renormalizes
a transition row or collapses a short positive edge to make that check pass.

For `m` truncated internal coordinates and a domain half-width `z` in their
prior marginal standard deviations, `2 m Φ(-z)` bounds the prior mass excluded
by the union of their tails. Since interval likelihood factors are at most one,
this also bounds absolute evidence loss from domain truncation **before
quadrature error**. Dividing by the computed evidence gives a relative-tail
proxy, not a certified error bound: that evidence is itself approximate. Nor
does a probability-mass bound alone control unbounded liability moments.

A normalized posterior is only an algebraic consistency check, and agreement
between a few grids is not a proof of accuracy at every finer grid. All failed
or budget-exhausted evaluations remain visible. Tiny positive branches, broad
prior domains, narrow observation intervals, and very low observation
probabilities can require substantially finer grids or wider domains.

## Independent correctness evidence

The focused tests compare against independent scalar Gaussian quadrature,
closed-form prior and truncated-Gaussian moments and densities built from a
dense shared-edge covariance, and stored R multivariate Gaussian rectangles. They also exercise
non-ultrametric trees, missing/internal observations, exact zero contraction,
fixed roots at category boundaries, reordered labeled data, declared state
order, branch-unit changes, extreme representable variance, and a 2,000-tip
polytomy whose ordinary observation probability underflows.

The R reference cases use matching cutpoints, root treatment, and observation
constraints. They were generated with R 4.3.3 and `mvtnorm` 1.3.3; the fixture
generation script is
[`generate_r_threshold_references.R`](generate_r_threshold_references.R).
The likelihood tolerance is 2 × 10⁻⁹ in absolute probability and the ancestral
category tolerance is 2 × 10⁻⁷, reflecting the stored reference resolution.
This comparison establishes agreement with independent integration. It does
not establish superior runtime or accuracy over an R threshold fitting package.

<!-- RESULTS_START -->
All six independent R cases pass the numerical and reference-comparison
gates. Maximum absolute discrepancies are **1.2e-12** for the observed
probability and **6.4e-11** for ancestral category probabilities.

| Study | Orders per interval | Completed cases | Passed all numerical gates |
| --- | --- | --- | --- |
| [Stored R references](results-threshold-pruning-references.json) | 64, 128, 256 | 6/6 | 6/6 |
| [Frozen cases, initial budget](results-threshold-pruning-development.json) | 64, 128, 256 | 12/12 | 9/12 |
| [Frozen cases, diagnostic refinement](results-threshold-pruning-development-refinement.json) | 128, 256, 512 | 12/12 | 12/12 |
| [Fresh scaling cases, 64–1,024 tips](results-threshold-pruning-scaling.json) | 64, 128, 256 | 20/20 | 10/20 |

All these studies use domains of 8 and 16 prior standard deviations. The
initial frozen-case budget passes 9/12 cases. Applying the larger grid to
**every** frozen case resolves all 12; the initial failures remain in their
own report. No evaluation raised an exception in any of the four studies.
All 46 focused correctness and cache/scoring tests pass, including direct
density comparisons against dense Gaussian conditioning.

The larger-tree study remains a bounded numerical stress test: **10/20 cases
pass**, and 10 remain explicitly unresolved at the stated budget. Reasons
overlap:

| Tips | Balanced | Asymmetric | Fixed-root star | Non-ultrametric |
| --- | --- | --- | --- | --- |
| 64 | Pass | resolution, kernel | Pass | Pass |
| 128 | Pass | resolution, kernel | Pass | Pass |
| 256 | Pass | resolution, domain, kernel | Pass | tail proxy |
| 512 | tail proxy | resolution, domain, kernel, tail proxy | Pass | tail proxy |
| 1,024 | tail proxy | resolution, domain, kernel, tail proxy | Pass | resolution |

“Tail proxy” means the conservative prior-mass bound is too large relative
to the observation probability; it does not establish that the displayed
posterior is inaccurate. “Resolution” or “kernel” identifies inadequate
refinement evidence even when normalized probabilities look plausible.
The asymmetric examples show why finite results alone are insufficient.
Fixed-root stars use analytic terminal probabilities and need no internal
continuous quadrature, so their favorable scaling is not representative of
arbitrary large trees.

Runtime, grid sizes, and every discrepancy are retained in the reports.
Elapsed times include model preparation and reconstruction, exclude process
startup, and were measured during concurrent local testing; they are descriptive
rather than a controlled package-speed comparison. These results support the
private fixed-cut foundation while identifying work needed before a general
large-tree or estimated-threshold inference interface.
<!-- RESULTS_END -->

The [integration record](results-threshold-pruning-integration.json) records
3,121 passing full-suite tests, six expected skips, and two expected deprecation
warnings. The 46 affected correctness/cache tests pass on the final source.
The research notebook executes with two reviewed figures and three rendered
tables, and an isolated documentation build passes.

## Study design and reproducibility

[`threshold_pruning_study.py`](threshold_pruning_study.py) separates numerical
evaluation from scoring. Each process task saves its input identity, controls,
likelihood, ancestral summaries, numerical diagnostics, and elapsed time.
The manifest retains executable-source hashes, environment versions, and the
complete input cases. Source hashes exclude Python docstrings; notebook and
Markdown edits do not invalidate numerical results. Bulky manifests and caches
are ignored under `cache-v1-threshold-pruning`; tracked reports are compact.

The reference suite contains all six stored R cases. The development suite
contains all 12 frozen difficult/control cases from the earlier subtree study,
now **conditioning on their generating cutpoints**. This is a different
inferential task from earlier free-cut MCMC. Its timing must not be described
as an equivalent-estimator speedup. A diagnostic refinement applies larger
grids to the entire frozen panel, retaining the initial report.

The scaling suite generates fresh, independent Gaussian edge innovations at
64, 128, 256, 512, and 1,024 tips for balanced, asymmetric, star, and
non-ultrametric trees. It uses three categories, root-prior integration except
for fixed-root stars, and deterministic streams keyed by size and shape. No
dataset is selected or regenerated on the basis of its outcome. This suite
measures cost and numerical resolution; one dataset per combination is not
an empirical coverage or recovery study. All runs in this milestone are local.

Run from the repository root in the development environment:

```bash
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

# Initial resolution and domain checks; repeat for development or scaling.
python -m validation.pcm_inference.threshold_pruning_study \
  --stage all --suite references --mode confirmation --workers 2 \
  --manifest validation/pcm_inference/cache-v1-threshold-pruning/references.json \
  --output validation/pcm_inference/results-threshold-pruning-references.json

# Higher-resolution diagnostic on every frozen development case.
python -m validation.pcm_inference.threshold_pruning_study \
  --stage all --suite development --mode confirmation --workers 2 \
  --orders 128 256 512 --tail-sds 8 16 \
  --manifest validation/pcm_inference/cache-v1-threshold-pruning/development-refinement.json \
  --output validation/pcm_inference/results-threshold-pruning-development-refinement.json

# Rescore saved evaluations without reconstructing models or recomputing fits.
python -m validation.pcm_inference.threshold_pruning_study \
  --stage score \
  --manifest validation/pcm_inference/cache-v1-threshold-pruning/development-refinement.json \
  --output validation/pcm_inference/results-threshold-pruning-development-refinement.json

python -m pytest tests/pcm/test_threshold_pruning.py \
  tests/pcm/test_threshold_pruning_study.py -q

python -m nbconvert --to notebook --execute --inplace \
  validation/pcm_inference/threshold-pruning.ipynb
```

Use `--mode quick` for a smaller numerical budget, and `--max-tips` to stop the
prespecified scaling design at 64, 128, 256, or 512 tips. Missing cache tasks
fail completion; failed evaluations cannot silently leave the denominator.
Scoring verifies recorded input identities and performs no numerical fits.

## Next development decision

The private engine supplies deterministic likelihoods and ancestral targets
under fixed cutpoints. Before using it inside a threshold sampler, the next
step is to improve resolution efficiency on short branches and broad domains,
and establish repeatable error control as cutpoints change. Only then should
we evaluate an outer sampler of threshold gaps with marginalized liabilities,
including independent posterior calibration. The existing public sampler
remains the inference interface for estimated thresholds.

## References

Hiscott, G., Fox, C., Parry, M., and Bryant, D. (2016). *Efficient recycled
algorithms for quantitative trait models on phylogenies*. Genome Biology and
Evolution. [doi:10.1093/gbe/evw064](https://doi.org/10.1093/gbe/evw064).
[Open manuscript](https://arxiv.org/abs/1512.00890).
The paper's Simpson-rule convergence result is not asserted for this
implementation's cut-split Gauss–Legendre scheme.
