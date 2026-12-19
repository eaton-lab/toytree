# OU attraction/liability updates and ancestral probability diagnostics

This milestone adds an innovation-coordinate alpha update to the existing
`sampler="blocked"` OU sampler and distinguishes diagnostics for a posterior
probability mean from diagnostics for posterior quantiles. The public default
remains `sampler="gibbs"`. Model priors, root conventions, diffusion, cutpoints,
state ordering and return types retain their existing meanings.

## Probability means and quantile diagnostics

Reinspection of the preceding 16-dataset blocked comparison found 260 failed
nonfixed node/category checks, including 251 with undefined tail ESS. These
counts overlap with real mixing failures. The
[archived diagnostic audit](results-threshold-probability-tail-audit.json)
records the counts and representative examples. Undefined quantile ESS alone does not
establish that the posterior probability mean was sampled poorly.

The ancestral estimator is a sequence of conditional probabilities or zero/one
category indicators. Its posterior mean is the desired category probability.
A pooled 95th percentile equal to the maximum possible value makes the indicator
used for that quantile ESS constant. This can occur even when the original
sequence moves and its mean has a small, estimable Monte Carlo error. The
[posterior documentation](https://mc-stan.org/posterior/reference/ess_tail.html)
distinguishes tail/quantile ESS from
[ESS for a mean](https://mc-stan.org/posterior/reference/ess_mean.html).

Probability summaries now require finite R-hat <= 1.01, bulk ESS >= 400,
**mean ESS >= 400**, finite MCSE, and variation in every chain. Tail ESS is
retained in the table, without gating a mean. For exactly balanced binary draws,
folding about the pooled median can also be constant; the informative rank
R-hat is then used alone. Continuous parameter/credible-interval diagnostics
retain their established bulk/tail rules, including the stored R references.

For a binary estimator, the smaller outcome must have at least 20 effective
occurrences, using `min(ESS_mean, number_of_draws) * min(p, 1-p)`. Otherwise the
status is `insufficient_events`. This is a conservative rare-event guard, not a
claim of guaranteed confidence-interval coverage. Smooth conditional expectations
are not Bernoulli counts and are not subjected to that count rule. A numerically
constant estimator remains `unvisited_or_unmoving` with undefined MCSE unless
constancy follows analytically from the model. A wholly unmoving chain still
fails. `max_probability_mcse` additionally applies the user's absolute probability
error target, using the same summaries as reconstruction.

Checks include independent Bernoulli repetitions, near-boundary mixtures,
balanced binary draws, smooth tiny probabilities, between-chain disagreement,
rare events, and unvisited states. Full-model repeated fits compare probabilities
and MCSE with independent OU posterior integrals. No diagnostic proves that an
unvisited posterior region is absent.

## Attraction update and acceptance ratio

For each positive edge, write

```
a = exp(-alpha*t)
d = 1-a
v = (1-exp(-2*alpha*t))/(2*alpha)
z = (x_child - a*x_parent - d*theta_regime)/sqrt(v).
```

Propose `log_alpha_new = log_alpha + Normal(0, proposal_sd)`. Keep the root,
optima, cutpoints and standardized innovations `z` fixed. Propagate liabilities
in preorder using the proposed `a`, `d`, and `v`:

```
x_child_new = a_new*x_parent_new + d_new*theta_regime + sqrt(v_new)*z.
```

The transformation is triangular on nonroot liability groups. Its log Jacobian
is `0.5 * sum(log(v_new)-log(v_old))`. This cancels the Gaussian transition
normalizations in the target-density ratio; quadratic innovation terms are
unchanged. The root and optimum priors are unchanged too. A feasible proposal
therefore has the ratio of **log-alpha Normal prior densities**. The random walk
is symmetric in log-alpha coordinates; adding an alpha-coordinate Jacobian would
be incorrect. Category constraints remain hard bounds: an infeasible proposal is
rejected, without clipping liabilities.

Zero-duration edges are contracted before sampling. All nodes in a contracted
group still share one liability. The unchanged root can be numeric, independently
estimated under its Normal prior, or tied to an optimum. Each proposal uses
O(nodes) work and memory without constructing a dense covariance matrix.

The centered alpha update and exact mean/liability updates are retained. The
new alpha update follows the mean updates and precedes the cut-gap updates. Its
separate proposal scale starts at 0.25 log-alpha units and uses the same
burnin-only adaptation schedule and bounds as the centered proposal. Fixed alpha
skips this move without consuming randomness. This is an implementation of
centered/noncentered interweaving, following the principle of
[Yu and Meng (2011)](https://doi.org/10.1198/jcgs.2011.203main); the OU transformation
and its acceptance ratio above are specific to this model.

## Execution and correctness

New per-chain diagnostics report `alpha_joint_proposals`, `alpha_joint_accepts`,
`alpha_joint_invalid_proposals`, `alpha_joint_support_rejections`,
`alpha_joint_tuning_steps`, and `alpha_joint_proposal_sd`. Counts include burnin.
All proposal state is checkpointed; adaptation stops before retained sampling.
The new blocked algorithm records `threshold-ou-blocked-v2`. Resumption requires
matching algorithm provenance, so a v1 blocked checkpoint cannot silently switch
transition kernels. The original Gibbs kernel/provenance is unchanged. Twelve short prefixes across
root conventions, fixed/free optima, zero edges and both algorithms are identical
to the preceding source when the new alpha move is omitted; their
[draw hashes](results-threshold-ou-alpha-prefixes.json) are retained. The
[reverse patch](fixtures/threshold_ou_alpha_previous_source.patch) recreates the
preceding production files exactly in an isolated checkout, including removal of
the two new internal modules. It is for historical reproduction, not for applying
to an active worktree during this study.

Exact gates check full density ratios including Jacobians, finite-difference
Jacobian determinants, reverse transformations, invariance of standardized
innovations, fixed parameters, ordinary support rejection versus invalid
arithmetic, serial/parallel equality, and interrupted/resumed execution.
Posterior checks use independently integrated first/second/cross moments and
ancestral probabilities, including additional estimated-alpha targets with an
independent prior root and a fixed root with supplied regimes.

## Declared comparison and calibration

`threshold_ou_alpha_study.py` compares the preceding mean-only blocked kernel
with mean-plus-alpha interweaving. A validation-only task-local ablation disables
just the new alpha update; it consumes no randomness and is always restored.
Both arms use the same new probability diagnostics. Thus sampling gains are
separate from changes to diagnostic classifications. The ablation is not a
public API option or a second production implementation.

The development panel retains the preceding datasets 0–5, 98 and 103 for each
of the single-optimum and supplied-regime models. The independent panel uses
designs 6–11, 99 and 102 with a **new seed family, 739021**, for both generation
and fitting. Each panel has 16 datasets and 32 paired fits. All outcomes remain
in the report. Before examining the independent results, the model, proposal
schedule, dataset selection, and thresholds are fixed. Confirmation uses four
chains, 20,000 sweeps per chain, 5,000 burnin and thinning one. Quick development
runs use 3,000/750. CPU efficiency includes fitting and coordinate summaries,
excluding reconstruction and archive writing. Compare the minimum coordinate
bulk ESS per fit CPU second, alpha diagnostics, and probability diagnostics.

`threshold_probability_mean_study.py` uses eight independent four-chain fits
for each of four small-tree targets: unknown alpha; unknown alpha and optimum;
supplied-regime optima; and unknown alpha with an independent prior root. Each
has a missing terminal whose three probabilities are integrated independently.
Both conditional and indicator estimates are assessed on the same fit. Fitting
uses 6,000/1,500 sweeps and seed family 493215. References are checked at two
quadrature tolerances. Reports retain actual errors, MCSE, two-MCSE coverage,
probability status, and every failure. A six-MCSE-plus-integration-tolerance gate
checks gross disagreement; eight repetitions per case give only a modest
empirical precision-calibration sample, not a universal coverage guarantee.

All study fits are cached individually with configuration and numerical-source
provenance. Comments, docstrings and documentation changes do not invalidate
fits. Scoring reads archives and never starts chains. Bulky caches remain
untracked. These are local runs; no remote execution, commit or push is needed.

```bash
# Run each comparison panel in a separate cache.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_ou_alpha_study \
    --stage fit --panel development --mode confirmation --jobs 4 \
    --cache /tmp/toytree-ou-alpha-development-v1
python -m validation.pcm_inference.threshold_ou_alpha_study \
    --stage score --cache /tmp/toytree-ou-alpha-development-v1 \
    --output validation/pcm_inference/results-threshold-ou-alpha-development.json

# Repeat using --panel independent and its own cache/output paths.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_probability_mean_study \
    --stage fit --jobs 4 --cache /tmp/toytree-probability-mean-v1
python -m validation.pcm_inference.threshold_probability_mean_study \
    --stage reference --jobs 2 --cache /tmp/toytree-probability-mean-v1
python -m validation.pcm_inference.threshold_probability_mean_study \
    --stage score --cache /tmp/toytree-probability-mean-v1 \
    --output validation/pcm_inference/results-threshold-probability-mean.json
```


## Completed probability calibration

All **32 fits completed and passed coordinate diagnostics**. Every one of the
**192 probability estimates** passed the probability-mean checks and the
prespecified six-MCSE-plus-integration-tolerance agreement gate. The
[calibration report](results-threshold-probability-mean.json) retains every
estimate and its independent target.

| Estimator | Estimates | Within two MCSEs | Largest absolute error / MCSE |
| --- | ---: | ---: | ---: |
| Conditional expectation | 96 | 93 | 2.18 |
| Category indicator | 96 | 93 | 2.68 |

Across case/state combinations, empirical repeat-to-repeat SD divided by RMS
reported MCSE ranged from **0.85 to 1.21** for conditional estimates and **0.63
to 1.49** for indicators. Each combination has eight repetitions, so these ratios
are descriptive, noisy calibration checks. Conditional estimates show close
agreement between observed variation and reported numerical precision on these
targets. The three probabilities within a fit are correlated, so the 192
comparisons are not 192 independent coverage experiments.

Coarse and fine integration targets differed by at most 1.67e-16. Separate
Bernoulli experiments test the diagnostic rule at probabilities 0.01, 0.5 and
0.99, with 80 independent repetitions per probability and a known analytic mean
variance. Deliberately stuck and scarcely visited sequences remain flagged.

## Completed confirmation comparisons

Both panels completed all 32 paired fits. The new move improved median minimum
coordinate bulk ESS per fit CPU second by **4.63 times** on the development
panel and **1.52 times** on the independent panel. Both variants use the revised
probability diagnostics, so these comparisons isolate sampling changes.

| Panel / update | Coordinate checks passed | All probability checks passed | Flagged node/category checks |
| --- | ---: | ---: | ---: |
| Development, means only | 13/16 | 12/16 | 21/896 |
| Development, means and alpha | 15/16 | 13/16 | 54/896 |
| Independent, means only | 14/16 | 9/16 | 67/902 |
| Independent, means and alpha | 16/16 | 10/16 | 19/902 |

The [development report](results-threshold-ou-alpha-development.json) and
[independent report](results-threshold-ou-alpha-independent.json) retain every
paired result, interval, timing and counter. Gains are not uniform. Development
case `single-005` still has poorly mixed root/optimum and liability coordinates:
its alpha checks improve, while flagged probability means increase from 15 to
50. Four additional probability checks are numerically constant in both arms.
On the independent panel the new sampler's 19 flagged checks comprise four
mixing flags, three insufficient-event flags and twelve unvisited/unmoving
estimators. Passing coordinate checks does not certify every category probability.

Nominal 95% intervals contain the generating values in 65/68 reported parameter
comparisons on development and 57/64 on the independent panel, identically for
both samplers. These small, heterogeneous panels include correlated and derived
parameters and stress cases; those counts are descriptive recovery checks,
not an independent-binomial coverage guarantee. The integrated posterior targets
and repeated probability experiments provide separate correctness evidence.

The [baseline audit](results-threshold-ou-alpha-baseline-audit.json) compares all
16 current means-only fits with the preceding blocked-v1 archives. Parameter
draw arrays and summaries, all 896 ancestral probability means, their MCSEs,
and their ESS values are identical. Revised probability-mean criteria reduce
flagged checks from 260 to 21, without changing the estimates. Remaining mixing,
rare-event and unvisited-state flags are retained.

## Integration verification

The [integration record](results-threshold-ou-alpha-integration.json) records
**3,418 passing tests, 13 skips, and no failures**, including 20 posterior checks
against independent OU integrals. All four threshold notebooks executed; the
original 68 code cells and their figure designs were preserved in this milestone.
The isolated documentation build passed, together with 12 browser checks across
desktop, tablet and mobile widths and 825 local article links/anchors. A 1,024-tip
smoke run completed; its deliberately short chains did not pass mixing checks.
This establishes execution at that size, not posterior convergence at that budget.

A subsequent documentation revision clarified the Bayesian model and biological
motivation, separated ASR interpretation from fitting, and added `docs/AGENTS.md`.
The shorter ASR notebook executed nine cells successfully; its reconstruction
figures were retained, and the fitting notebooks' code stayed unchanged. The
revised build passed 12 responsive browser checks and 791 local link/anchor checks.
The integration record keeps this revision separate from the original 68-cell run.
