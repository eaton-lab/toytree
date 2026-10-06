# Sampling thresholds with integrated liabilities

> Research archive: these engines now live outside the installed package in
> [`research/threshold`](research/threshold/README.md). This report retains the
> original outcomes and provenance. See the [current supported fitter](README-threshold.md).


This report preserves the original prototype measurements and stopped proposals.
The subsequent [domain-refinement milestone](README-threshold-tail-refinement.md)
records the revised integrator and repeated studies; the research notebook now
uses newer results, including the subsequent
[observation-bound study](README-threshold-observation-bounds.md). Historical
result files below remain unchanged.

This milestone implements a **private Bayesian research sampler** for estimated
threshold gaps. It samples the gaps while the adaptive pruning engine integrates
the Brownian liabilities. The public threshold fitter and its default sampler
are unchanged. The [executed research notebook](threshold-pruning-posterior.ipynb)
walks through an observed tree, posterior fitting, diagnostics, ancestral
uncertainty, independent comparisons, and computational cost.

The implementation is in
[`_threshold_pruning_sampler.py`](research/threshold/_threshold_pruning_sampler.py).
It uses the existing model's alignment, ordered states, missing observations,
zero-edge grouping, proper root prior or fixed root, and identifiability
conventions: Brownian diffusion one and first threshold zero. No optional
dependency or public `sampler="pruning"` option is introduced.

## Posterior and transition kernel

For log gaps `z`, the target is `P(observations | z) p(z)`. Each log gap has
the existing proper Normal prior. The positive gaps are `exp(z)` and thresholds
are their cumulative sums above zero. Because the sampled coordinates and prior
are both log gaps, there is no additional gap Jacobian. Integrating a free root
uses its proper Normal prior exactly once; fixing the root removes that integral.

A symmetric joint Normal random walk proposes all log gaps. A bounded scalar
proposal multiplier adapts during warmup only, then freezes. Independent chain
seeds follow the existing simulation/MCMC RNG contract. Thinning affects retained
storage, not the transition kernel. Four chains are used in the confirmation
studies. Parameter diagnostics distinguish completed execution from passing
R-hat, bulk ESS and tail ESS checks.

The initial study exposed an avoidable numerical burden: proposals many prior
standard deviations away can demand extreme liability domains even when their
posterior acceptance probability is negligible. It is incorrect to count an
unresolved integral as an ordinary rejection. Instead, the sampler now draws
the Metropolis uniform before integration and uses the mathematical bound
`P(observations | z) <= 1`. If even the candidate's prior density cannot beat
that uniform times the current target density, rejection is already certain.
The code records these exact bound rejections separately. A regression test
confirms identical trajectories with and without this shortcut on a case where
full evaluation resolves every proposal.

Every remaining proposal must pass the adaptive engine's resolution, domain,
and tail checks. Unresolved integration, unrepresentable cuts, or a resource
stop makes the affected chain incomplete. Its valid prefix remains available,
with NaNs marking the unfilled suffix. Combined posterior summaries are withheld.
The initial failed study remains in
[`results-pruning-posterior-initial.json`](results-pruning-posterior-initial.json);
its datasets and seeds are retained in the revised comparison.

## Ancestral uncertainty

For each retained threshold draw, pruning returns conditional category
probabilities and liability means and variances. Averaging the probabilities
integrates over threshold uncertainty. Liability uncertainty uses

`Var(L | y) = E[Var(L | thresholds, y)] + Var(E[L | thresholds, y])`.

The ancestral table reports both variance components. Conditional means are
not liability draws: their spread alone would omit the first term. The prototype
does not manufacture Gaussian credible intervals or joint liability samples.
Convergence of the gap parameters is assessed separately from Monte Carlo
precision of ancestral probabilities, which has its own saved-chain diagnostics.

## Independent validation design

The [reference integrator](threshold_pruning_posterior_reference.py) imports no
production model, simulator, pruning message, or Gaussian interval helper. It
integrates terminal Normal probabilities over the ancestor and over independent
Normal log-gap priors using tensor Gauss-Legendre rules. It compares orders
48 and 64 and prior domains of nine and ten standard deviations. Category
boundaries split the ancestor integral; the one-gap fixed-root case also splits
the gap integral where its cut crosses the root. This latter discontinuity was
caught by the reference's own resolution check before any chain comparison.

Independent targets include evidence, first and second moments of every log gap
and cumulative threshold, ancestral liability moments, category probabilities,
and marginal 2.5%, 50%, and 97.5% quantiles. The two-gap cases also compare a
cross moment and the joint probability below both marginal medians. The reference
checks all these integrations at different resolutions, including CDF values.
Analytic prior-only tests and the previously stored independent Gauss-Hermite
fixture provide additional checks on the reference itself. Fixed-root cases with
multiple unknown gaps are explicitly outside this reference's supported domain.

The staged panels are:

1. Three states and one unknown gap: integrated root, fixed root, and a non-star
   observed clade with a missing outside tip.
2. Four states and two unknown gaps: a star and a non-star clade with an additional
   missing observation.
3. Independently generated 16-tip balanced and asymmetric trees for computational
   comparison with Gibbs and blocked sampling. These have no independent full
   posterior integral and do not contribute to reference-accuracy pass counts.

All four estimators use the same model, input observations, seeds, warmup, and
retained iteration counts within each reference case. The two pruning runs use
ordinary and tighter inner tolerances. Accuracy gates require complete execution,
parameter R-hat <= 1.01, bulk/tail ESS >= 400, and functional discrepancies no
larger than six of that functional's own autocorrelation-adjusted MCSEs plus
2e-7 reference tolerance. Quantile checks use CDF indicators at independent
quantiles. Saved convergence flags are rechecked against the actual parameter
draws during scoring. Results are finite-case reference comparisons, not
population-level simulation-based calibration or coverage estimates.

## Measured outcomes

All **20/20 reference fits** complete, pass their parameter diagnostics, and
pass **320/320 functional comparisons**: 12 fits on the one-gap panel and eight
on the two-gap panel. This includes all five ordinary pruning fits and all five
fits with tighter integration tolerances. The largest discrepancy is 3.31 MCSEs
(with the reference tolerance included), below the prespecified six-MCSE gate.
The largest independent reference-resolution change is 1.11e-9. Across all five
paired pruning runs, the largest compared posterior-estimate change under tighter
tolerances is 1.99e-10. No dataset, seed, or failed initial fit was discarded.

| Reference-case measure | Pruning | Gibbs | Blocked |
| --- | ---: | ---: | ---: |
| Complete / attempted | 5 / 5 | 5 / 5 | 5 / 5 |
| Posterior reference checks passed / fits | 5 / 5 | 5 / 5 | 5 / 5 |
| Median minimum log-gap ESS per second | 18.2 | 421.5 | 363.5 |
| Observed range of log-gap ESS per second | 8.3–34.1 | 97.4–698.4 | 216.1–614.0 |
| Peak worker RSS range (MiB) | 117.5–120.8 | 120.5–128.1 | 120.2–128.5 |

Pruning improves ancestral probability precision per unit time over Gibbs in
two of 16 nonconstant category comparisons. The comparison uses the inverse of
`MCSE^2 * seconds`, so it accounts for both estimator variance and computational
cost. Gains range from 0.018 to 1.52 times Gibbs across these categories. These
measurements support conditional averaging for some summaries, but do not show
a consistent computational advantage for this sampler.

The independent 16-tip benchmark uses four chains, 1,500 iterations including
300 warmup iterations, and a 180-second cooperative limit per pruning chain.
Each required integral has a 10-second limit and 256 MiB array-work reservation.

| Tree | Pruning | Gibbs | Blocked |
| --- | --- | --- | --- |
| Balanced | Incomplete, 91.2 s; integration-order limits | Complete, converged, 8.9 s | Complete, converged, 8.2 s |
| Asymmetric | Complete, converged, 469.5 s | Complete, converged, 5.4 s | Complete, native convergence flag false, 7.9 s |

The common gap/cut diagnostics pass in all five completed benchmark fits. The
blocked result's native convergence flag also checks sampled liabilities; five
liability R-hat values remain above 1.01 in the short asymmetric run. Pruning
retains conditional moments instead of liability draws, so it cannot offer that
same latent-draw convergence check. The two meanings are kept distinct.

The asymmetric replicate has all 16 tips in the lowest category. It provides
no information about the positive gaps, whose posterior is their prior. It is
retained as generated, not replaced by a more informative dataset. The balanced
replicate has ten lowest-state tips and three in each other state. These two
inputs are useful stress examples, not representative recovery estimates.
Pruning retains 2.90 MiB of arrays per 16-tip fit versus 1.21 MiB for the existing
samplers, because it stores conditional moments and category probabilities at
every internal node and saved draw. Whole-worker peak RSS is about 141 MiB versus
146–147 MiB here; this includes imports and temporary work and is environment
specific. Timings are descriptive local task measurements with single-threaded
numerical libraries and concurrent workers.

The [failure audit](results-pruning-posterior-stop-audit.json) replays the first
two failed balanced-tree chains. Their stopped log-gap proposals are 1.9745 and
1.7707. Raising maximum quadrature order from 32 to 64 resolves only the second;
narrower panels still leave the first unresolved. Starting with a wider coordinate
domain and transition band (20 prior standard deviations) resolves both within
the same ten-second work limit. This supports investigating the interaction of
resolution and tail-domain refinement on unlikely proposals. The audit does not
replace or retrospectively mark the failed benchmark fit as successful.

See the compact [one-gap](results-pruning-posterior-one.json),
[two-gap](results-pruning-posterior-multi.json), and
[benchmark](results-pruning-posterior-benchmark.json) reports. All **115 focused
tests** pass, including the new storage-stride check; Ruff and the isolated
Zensical build pass. The final executed notebook and browser review are recorded
in the [integration record](results-pruning-posterior-integration.json). The full
repository suite was not repeated for this private addition; the preceding
full-suite record and its pre-existing network-parser failure remain documented
in [the earlier integration record](results-threshold-adaptive-integration.json).

## Reproduction and provenance

The [study runner](threshold_pruning_posterior_study.py) saves each fit and failure
with input, seed, configuration, environment, and executable-source provenance.
Prose edits do not invalidate fits. Each fit task runs in a fresh worker, so peak
RSS includes the same imported process baseline. Retained-array memory is also
reported, separately from quadrature work and Python overhead. Array reservations
and time limits are cooperative controls, not OS-enforced memory or time caps.

```bash
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

# Run one first; inspect its accuracy gates before proceeding to multi.
python -m validation.pcm_inference.threshold_pruning_posterior_study \
  --suite one --mode confirmation --workers 2 \
  --manifest validation/pcm_inference/cache-v1-pruning-posterior/one.json \
  --output validation/pcm_inference/results-pruning-posterior-one.json

# Repeat with --suite multi and then --suite benchmark, changing the two
# output basenames to match the selected suite. --mode quick is a smoke run.

# Rescore saved arrays and reference targets without refitting either.
python -m validation.pcm_inference.threshold_pruning_posterior_study \
  --stage score \
  --manifest validation/pcm_inference/cache-v1-pruning-posterior/one.json \
  --output validation/pcm_inference/results-pruning-posterior-one.json

# Replay the two stopped balanced-tree proposals and bounded refinements.
python -m validation.pcm_inference.audit_threshold_pruning_posterior

python -m pytest tests/pcm/test_threshold_pruning_sampler.py \
  tests/pcm/test_threshold_pruning_posterior_study.py -q
python -m nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.timeout=600 \
  validation/pcm_inference/threshold-pruning-posterior.ipynb
```

Bulky caches under `cache-v1-pruning-posterior` remain untracked. Compact reports
retain unsuccessful fits in the denominator. No remote run was needed. Existing
remote branch/commit/sync instructions in the module validation roadmap apply
before any substantial remote study.

## Scope and remaining work

This prototype stores conditional summaries for every retained draw and internal
node. Those arrays can become large; allocation is checked before creating them.
It does not yet support durable checkpoints, parallel execution of chains within
a fit, public result compatibility, or terminal reconstruction. The earlier
1,024-tip asymmetric-tree budget exhaustion is still unresolved. A public option
needs evidence of practical benefit and a separate interface/execution review.

## References

Hastings, W. K. (1970). *Monte Carlo sampling methods using Markov chains and
their applications*. Biometrika 57:97–109.
[doi:10.1093/biomet/57.1.97](https://doi.org/10.1093/biomet/57.1.97).

Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., and Bürkner, P.-C. (2021).
*Rank-normalization, folding, and localization: An improved R-hat for assessing
convergence of MCMC*. Bayesian Analysis 16:667–718.
[doi:10.1214/20-BA1221](https://doi.org/10.1214/20-BA1221).

The numerical tree-pruning origin is discussed in the
[fixed-threshold report](README-threshold-pruning.md).
