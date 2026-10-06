# Screening threshold proposals with observation bounds

> Research archive: these engines now live outside the installed package in
> [`research/threshold`](research/threshold/README.md). This report retains the
> original outcomes and provenance. See the [current supported fitter](README-threshold.md).


The private threshold-gap sampler now uses observed categories to reject some
proposals before numerical liability integration. The posterior target, proposal
stream, warmup adaptation, and root model are unchanged. Proposals that cannot
be rejected by a bound still require the complete adaptive integration checks.
Numerical failures remain incomplete chains.

The [preceding refinement milestone](README-threshold-tail-refinement.md) repaired
two recorded quadrature-order failures. Its balanced-tree benchmark then reached
later time or maximum-domain limits. This milestone captures those later stops
and tests whether a cheap, conservative probability bound can avoid unnecessary
integration. It remains private; no public sampler option or dependency is added.

## Why a single observation helps

For the vector of observed categories `y` and proposed cutpoints `c`,

`P(y | c) <= min_i P(y_i | c)`.

Each observed liability has a univariate Normal marginal under the Brownian
model. Its variance is the root prior variance plus accumulated branch time;
a fixed root contributes zero variance and changes the marginal mean. Internal
observations use the same rule. Exactly zero branches share a single liability,
and missing observations impose no constraint.

The inequality remains valid when observations are phylogenetically correlated.
Multiplying their marginal probabilities would generally be incorrect. An
observation that is very improbable under the proposed thresholds can provide
a useful upper bound on the joint probability without approximating that joint
probability by independent tips.

## Conservative Gaussian envelopes

The implementation bounds each Normal interval probability analytically, using
the smaller of two envelopes:

- Interval width times the largest Normal density in that interval.
- For an interval entirely on one side of the mean, `exp(-d²/2) / 2`, where `d`
  is the standardized distance to its nearest endpoint.

The second inequality follows by writing
`phi(z+d) = phi(z) exp(-d²/2-d*z)` and integrating over `z >= 0`.
The first follows by replacing the density throughout an interval by its maximum.
Taking the smaller valid bound remains valid. These envelopes are deliberately
conservative; they need not equal the individual probability.

All comparisons use log probabilities. Finite category widths are preserved in
liability units before taking logs, and the calculation avoids subtracting nearly
equal CDF values. Large standardized distances are capped downward before
squaring, making the bound looser while avoiding overflow. Floating-point margins
also loosen the bound. A nonrepresentable envelope falls back to probability one;
it never becomes an artificial zero. Only an incompatible observed point mass
at a fixed root has exact zero support.

The sampler first tries its existing bound `P(y | c) <= 1`. If necessary, it
then evaluates the observation bound and uses the **same** Metropolis random
draw to decide whether rejection is already established. The second comparison
includes `loglik_tolerance` slack for the numerically evaluated current target.
No extra random numbers are consumed, and ordinary accepted-state reconstruction
continues to use the full pruning calculation. This is still a numerically
integrated posterior, not a claim of exact or certified quadrature.

## Inspecting work and failures

Per-chain diagnostics distinguish `unit_bound_rejections`,
`observation_bound_rejections`, exact `support_rejections`, attempted target
calculations, actual integration calls, and successful/failed inner evaluations.
`likelihood_bound_rejections` is the total of the two finite-bound shortcuts.

A stopped chain now retains a compact `failure` record: whether it stopped during
initialization, a proposal, or between proposals; current and proposed log gaps;
current log target; the acceptance random draw and bound comparison; work controls;
and the attempted integration table when available. Large quadrature grids are
not retained. The original observations, model settings, and chain seeds are
already preserved in each study task. An initialization or between-step stop
never receives a fabricated Metropolis comparison.

The [diagnostic replay](threshold_rejection_audit.py) disables only the new
observation bound in an isolated worker and uses the first two balanced-tree
benchmark streams. It retains all stops. Its score stage recalculates bounds
from saved proposals without replaying chains or performing numerical integration.
This diagnostic experiment does not replace the full four-chain benchmark.

## Validation and measured outcomes

All **144 focused tests** pass, including 20 checks specific to observation
bounds and their failure audit. The strengthened trajectory assertion also
passes separately on all three tested model configurations.

| Check | Outcome |
| --- | --- |
| Independent posterior targets | 20/20 fits and 320/320 functional comparisons pass. |
| Tighter integration tolerances | All five paired comparisons pass; maximum estimate change below 2 × 10⁻¹⁰. |
| Saved trajectories before/after screening | All ten pruning reference runs have identical threshold draws, ancestral means/second moments, and category probabilities. |
| Avoided work | 8,354 additional proposal integrations avoided across the five ordinary reference fits; 19.64% fewer quadrature evaluations in aggregate. |
| Individual work reductions | Approximately 17–22% across ordinary and tighter reference runs. |
| Recorded numerical stops | Both captured proposals would be rejected by the new bound using their saved Metropolis draws. |

The diagnostic replay records a time-limit stop at proposed gap 11.4759 and a
maximum-domain stop at gap 33.2726. Their rejection margins under the new bound
are 3.66 and 109.23 log units, respectively. This calculation proves that those
specific comparisons can bypass integration; it does not classify arbitrary
numerical failures as rejections.

See the compact [one-gap](results-threshold-observation-bound-one.json),
[two-gap](results-threshold-observation-bound-multi.json),
[saved-failure audit](results-threshold-observation-bound-audit.json), and
[trajectory/work comparison](results-threshold-observation-bound-comparison.json).
The comparison also checks overlapping retained draws in incomplete benchmarks:
384 balanced and 4,765 asymmetric draws agree exactly with their historical
counterparts. These prefix checks do not establish complete-chain convergence.

### Runtime remains limiting

The repeated benchmark retains four chains, 1,500 iterations including 300
warmup iterations, a 180-second cooperative limit per pruning chain, and the
original 10-second/256-MiB per-integral controls.

| Tree | Pruning | Gibbs | Blocked |
| --- | --- | --- | --- |
| Balanced | Incomplete, 720.0 s | Complete and converged, 5.7 s | Complete and converged, 9.7 s |
| Asymmetric | Incomplete, 599.2 s | Complete and converged, 7.4 s | Complete, native convergence flag false, 10.1 s |

The balanced chains reach 682, 565, 644, and 635 iterations before their time
allowances expire. The asymmetric chains reach 1,500, 1,465, 1,500, and 1,500
iterations: one chain exhausts its allowance shortly before completion. All
five stops occur inside integrations limited by the remaining per-chain time.
Their proposal states and numerical attempts remain in the report. Combined
posterior summaries are withheld for both incomplete pruning fits.

The asymmetric pruning fit completed in the preceding run. These local wall-clock
measurements vary with execution conditions; the current incomplete result is
retained. The measured reduction in quadrature work does not establish a runtime
or completion advantage over the existing samplers. The four completed Gibbs/
blocked fits pass the common gap/cut checks; the blocked asymmetric fit additionally
flags five sampled liabilities with R-hat above 1.01. Pruning does not generate
joint liability draws and cannot supply that same diagnostic.

The asymmetric dataset still has all tips in the lowest category. Its positive
gaps retain their prior distribution, so this is not evidence of gap recovery.
Across the five independent reference cases, median log-gap ESS per second is
about 16 for pruning, 391 for Gibbs, and 382 for blocked sampling. The
[benchmark report](results-threshold-observation-bound-benchmark.json) retains
all six tasks, including both incomplete fits. This milestone remains private;
the separate 1,024-tip fixed-threshold resource limit is unchanged and was not
rerun for this sampler-only optimization.

The [executed research notebook](threshold-pruning-posterior.ipynb) illustrates
the observation bound and reads the saved failure comparisons. The
[integration record](results-threshold-observation-bound-integration.json)
records source provenance, execution checks, browser review, and the documentation
build. Full-repository tests were not repeated; the previous full-suite record
and its independently confirmed network-parser failure remain in
[the earlier integration record](results-threshold-adaptive-integration.json).


Independent scalar Normal integration checks the envelopes, including narrow
categories and extreme tails. A correlated star example demonstrates why products
of marginal probabilities would be invalid. Other tests cover missing and internal
observations, zero-edge groups, fixed roots, branch-unit changes, reproducible
proposal streams, retained ancestral summaries, and replayable numerical failures.

The posterior study preserves the one-gap, two-gap, missing-clade, and fixed-root
reference cases, with ordinary and tighter integration controls. Each complete fit
is checked against independently integrated posterior moments, quantiles, joint
behavior where applicable, and ancestral probabilities. The benchmark retains its
original datasets, seeds, iteration counts and time limits, including failures.

## Reproduction

```bash
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

# Capture numerical stops with only the historical likelihood bound of one.
python -m validation.pcm_inference.threshold_rejection_audit \
  --manifest validation/pcm_inference/cache-v1-pruning-posterior/bounds-audit.json \
  --output validation/pcm_inference/results-threshold-observation-bound-audit.json

# Recompute observation bounds from saved stops, without fitting or integration.
python -m validation.pcm_inference.threshold_rejection_audit --stage score \
  --manifest validation/pcm_inference/cache-v1-pruning-posterior/bounds-audit.json \
  --output validation/pcm_inference/results-threshold-observation-bound-audit.json

# Validate one-gap posteriors, then repeat with multi and benchmark basenames.
python -m validation.pcm_inference.threshold_pruning_posterior_study \
  --suite one --mode confirmation --workers 2 \
  --manifest validation/pcm_inference/cache-v1-pruning-posterior/bounds-one.json \
  --output validation/pcm_inference/results-threshold-observation-bound-one.json

# Compare saved trajectories and work counts with the preceding milestone.
python -m validation.pcm_inference.compare_threshold_rejection_work \
  --output validation/pcm_inference/results-threshold-observation-bound-comparison.json

# --stage score reuses saved fits and independent targets without refitting.
python -m pytest tests/pcm/test_threshold_pruning_bounds.py \
  tests/pcm/test_threshold_pruning_sampler.py \
  tests/pcm/test_threshold_pruning_posterior_study.py -q
```

The numerical source, diagnostic policy, configurations, inputs, and seeds are
recorded separately from prose. Documentation edits do not invalidate fits.
Bulky per-task caches remain ignored; compact reports retain failures and missing
tasks. No remote execution was required. The module roadmap's branch/commit/sync
instructions still apply before a substantial remote run.

## References

The [original posterior report](README-threshold-pruning-posterior.md#references)
cites the Metropolis algorithm and convergence diagnostics. The
[pruning report](README-threshold-pruning.md) describes the numerical integration
and its independent Gaussian/R references. The probability-envelope inequalities
used here are derived above; they do not introduce a new evolutionary model.
