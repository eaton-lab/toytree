# Observed-predictor phylogenetic threshold regression

`tree.pcm.pgls_threshold()` enumerates admissible predictor partitions and fits a
shared cutoff with response-specific jumps. Its `compare_linear()` method
calibrates the best step's advantage over a continuous association by repeating
the **entire search** under a fitted continuous Gaussian null. This is an
experimental low-dimensional, fixed-predictor method; it is distinct from the
latent-liability discrete threshold models.

## Model and public contract

Compare `Y = X B + t b + E` against `Y = X B + I(t > tau) d + E`, with
`Cov(vec_row(E)) = C_lambda kron Sigma`. `X` includes an intercept and prespecified
nuisance covariates, excluding the tested predictor. Fits use ML, not REML. The
BM kernel is divided by the original maximum root-to-tip depth. Every candidate
has its own fitted residual covariance and, when free, its own lambda within the
specified bounds (default `[0,1]`). The existing multivariate PGLS backend profiles
coefficients and covariance and evaluates lambda endpoints and bracketed optima.
No diagonal jitter, pseudoinverse, or measurement-error correction is inserted.

Inputs require one complete labeled row per tip; scalar or multivariate continuous
responses; and a fixed finite numeric predictor. All responses share the same
nuisance design and cutoff. At least five tips per side are required; larger
`min_group_size` values must be specified before inspecting results. Ties are
indivisible. The profile has one record for each eligible split of distinct
predictor values, including failures. A failed or rank-deficient candidate makes
the search incomplete and blocks inference. Two predictor levels give equivalent
continuous and step designs; descriptive fits are available but the shape test
raises an identification error.

The returned interval `[lower, upper)` contains the cutoff values that induce the
selected observed partition under the strict `t > tau` inequality. It is not a
confidence interval. The midpoint is merely a representative. Ordinary
fixed-cutoff coefficient intervals are intentionally not supplied after searching.
The selected jumps' signs are not constrained. The nuisance-only likelihood is
provided for context, not used as the continuous-null comparison.

`profile` retains group sizes, log likelihoods and losses, convergence, lambda
boundaries, and maximal pure clade covers. A cover can contain single tips;
`one_clade_separation` means at least one group is exactly one descendant clade.
It does not reconstruct ancestral transitions or count independent shifts.
Selected-design leverage is in Cholesky-whitened tip-order coordinates, not raw-tip
influence. Observed optimizer records retain the full covariance search.

For `delta = 2(logL_best_step - logL_continuous)`, bootstrap responses from the
fitted continuous mean and covariance, hold the tree/design fixed, and refit the
continuous model and **every eligible partition**. Retain negative deltas because
the shapes are nonnested. The upper-tail plus-one p-value is
`(1 + count(delta_star >= delta)) / (B + 1)`. Report Monte Carlo error separately
from uncertainty in the fitted null. Failed replicates retain their records;
any failure withholds the p-value rather than reducing its denominator. The
bootstrap output retains each attempted partition, not just each winning cutoff.
A failure before partition enumeration is explicitly recorded as zero attempted
candidates.

A small p-value indicates an unusual relative fit under the fitted linear null;
check that delta is positive before describing the step as better fitting. It
does not distinguish a discontinuity from a steep sigmoid or establish molecular
bistability, causal direction, or opposing jumps with simultaneous confidence.

## Deterministic validation

`tests/pcm/test_pgls_threshold.py` provides 27 tests, including parameterized cases:

- Independent branch-incidence tree covariance, dense inverse GLS, and full
  multivariate Gaussian log-density calculations for every candidate partition.
- Exact reduction to an explicitly constructed indicator in multivariate PGLS
  with lambda fixed at 0, 0.7, and 1, and with estimated lambda.
- Independent replay of bootstrap random draws, continuous fits, all candidate
  fits, winning partitions, and the final tail count.
- Refitting free lambda in every bootstrap candidate, with distinct fitted values.
- Tied predictors, half-open cutoff intervals, adjacent floating-point values,
  negative test statistics, group-size restrictions, and invalid designs.
- One-clade separation, nuisance confounding, singular/failed candidates,
  all-candidate bootstrap failures, retained denominators, and unavailable p-values.
- Input/display-table mutation isolation, tip/response label reordering, original
  non-ultrametric tree preservation, branch-unit scaling, and lazy public exports.

The 24 multivariate regression tests cover the reused Gaussian backend. These
checks establish numerical and API behavior, not statistical calibration.

## Predeclared repeated-sampling study

`manifest.json` was written before generating the study results. `study.py` uses
its own branch-incidence covariance and Gaussian draws, not the public flower or
regression simulators. Every trial gets a fresh tree and predictor, with independent
seed streams for the design, responses, and bootstrap. It uses two responses,
residual lambda 0.7, process covariance `[[0.3,0.08],[0.08,0.25]]`, and 99 bootstrap
replicates per dataset. All tested candidates are searched in every bootstrap.

Six matched-null scenarios have 100 trials each. Four use 30 species and fixed
lambda: no association, strong linear association, a phylogenetic linear predictor,
and nearly one-clade separation with a continuous relationship. Two use 24 species
and estimate lambda: no association and a phylogenetic linear relationship.

Four separate 50-trial scenarios use 30 species and fixed lambda: a true step,
an asymmetric true step (8 tips in its smaller generating group), noisy observed
predictors under a latent continuous relationship, and a steep smooth sigmoid.
The noisy-predictor and sigmoid scenarios are misspecification/specificity studies,
not matched-null calibration. True-step recovery concerns observed allocations,
not cutoff confidence-interval coverage. No dataset is selected by its response
or fitted significance.

The criterion is rejection at p <= 0.05. Each scenario reports its attempted,
completed, and failed denominator and an exact binomial 95% interval. A prespecified
one-sided binomial test for excess null rejection is adjusted by Holm over the six
matched-null scenarios. Passing this screen cannot prove exact calibration:
100 outer trials and 99 inner replicates have limited resolution, and conservative
rejection rates also matter. Power and misspecification scenarios never enter this
null-size screen.

| Scenario | Rejections / completed | Rejection rate (exact 95% interval) | Failed / attempted |
| --- | ---: | ---: | ---: |
| No association; fixed lambda | 5 / 100 | 5.0% (1.64–11.28%) | 0 / 100 |
| Strong linear; fixed lambda | 1 / 100 | 1.0% (0.03–5.45%) | 0 / 100 |
| Phylogenetic linear; fixed lambda | 1 / 100 | 1.0% (0.03–5.45%) | 0 / 100 |
| One-clade linear; fixed lambda | 1 / 100 | 1.0% (0.03–5.45%) | 0 / 100 |
| No association; estimated lambda | 1 / 100 | 1.0% (0.03–5.45%) | 0 / 100 |
| Phylogenetic linear; estimated lambda | 1 / 100 | 1.0% (0.03–5.45%) | 0 / 100 |
| True step | 50 / 50 | 100.0% (92.89–100.00%) | 0 / 50 |
| Asymmetric true step | 50 / 50 | 100.0% (92.89–100.00%) | 0 / 50 |
| Noisy observed TF; latent linear association | 5 / 50 | 10.0% (3.33–21.81%) | 0 / 50 |
| Smooth sigmoid | 49 / 50 | 98.0% (89.35–99.95%) | 0 / 50 |

These intervals describe repeated-study rejection proportions, not individual bootstrap p-values. The first six rows are matched-null scenarios; the last four have different scientific roles and are not false-positive-rate estimates.

True step: exact generating tip partition recovered in 100.0% of completed datasets; mean tip-allocation accuracy 100.0%.
Asymmetric true step: exact generating tip partition recovered in 100.0% of completed datasets; mean tip-allocation accuracy 100.0%.

The one-clade diagnostic was flagged in 99.0% of selected fits in the one-clade continuous scenario. This is a descriptive flag, not inferred transition replication.

No matched-null scenario triggered the predeclared Holm-adjusted excess-rejection screen. Rejection was often conservative, so this study does **not** establish uniformly nominal 5% behavior or universal bootstrap calibration. Larger studies, more covariance regimes, and less idealized sampling remain necessary. The method remains experimental.


`results.json` contains every saved trial, implementation hashes, full failure
counts, and scenario summaries. `study.py` specifies the seed derivation. Checkpoints are atomic and retain
failed trials; restart never selectively drops scientific failures. The first
runner attempts failed to serialize a NumPy count before any checkpoints were
written; those attempts are not used as study results and the same declared seeds
were rerun after correcting serialization. One run was deliberately checkpointed
and resumed with more workers. `execution_revisions` records the final formatting,
integer count display, compact representation, and two-level-identification guard;
these do not change any study model or simulated dataset. `model-at-start.txt` and
`study-at-start.txt` preserve the initial source. The recorded results are not
silently relabeled as having used another implementation revision.
`final-source-replay.json` audits trial zero in every scenario on the final model
source; these are deterministic replays, not additional calibration datasets.
`replay.py` reproduces that audit once the main study is complete.

## Reproduce

From the repository root:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest \
  tests/pcm/test_pgls_threshold.py tests/pcm/test_pgls_multivariate.py -q

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python \
  validation/pcm_inference/pgls_threshold/study.py --workers 4 \
  --output /tmp/toytree-threshold-replication.json

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python docs/nb_to_md.py \
  cookbook-pgls-threshold-switches
python -m zensical build -f mkdocs.yml
```

Use a fresh output path for a replication with changed source; existing checkpoints
can only resume when the recorded source and manifest hashes agree. The executed
canonical notebook is `docs/src/cookbook-pgls-threshold-switches.ipynb`.

## Scope still requiring extension

The current bootstrap is conditional on **one prespecified TF** and its observed
values. Multiple TFs, selected covariates, or selected group-size rules introduce
additional searches. Use prespecified multiplicity correction or implement a
bootstrap reproducing every selection step. Observation-error covariance,
uncertain latent expression means, censored pigments, clade-held-out predictive
comparison, tree-ensemble integration, and response-based ascertainment are not
implemented by this function. The affine hierarchical PGLS sampler cannot simply
be given a hard step in a latent predictor. A separately validated allocation,
integration, or smooth-link model is needed. Clade covers are descriptive and do
not replace leakage-free predictive validation.

References: [Boettiger, Coop, and Ralph (2012)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3448289/)
provides the simulation-based phylogenetic model-comparison motivation.
[Davies (1987)](https://doi.org/10.1093/biomet/74.1.33) addresses searched nuisance
parameters; its analytic reference distribution is not the nonnested bootstrap
implemented here.
