# OU threshold joint mean/liability updates

This is the historical **blocked-v1** milestone. The subsequent
[attraction/liability update and probability-diagnostic audit](README-threshold-ou-alpha.md)
extends the optional sampler and distinguishes probability means from quantile
diagnostics. The original comparison numbers below are preserved under the
rules and source version used for that study.

`fit_discrete_threshold_mcmc(..., model="OU", sampler="blocked")` adds exact
conditional joint updates to the existing OU Metropolis-within-Gibbs sweep.
The default remains `sampler="gibbs"`. Root conventions, priors, identified
scale, cutpoints, and public result types are unchanged. This milestone targets
coupling between optima, a free root, and latent liabilities. Alpha retains its
centered log-scale Metropolis update; no universal mixing improvement is assumed.

## Derivation

At fixed alpha, each positive-duration edge has

```
x[c] = a[e] * x[p] + d[e] * theta[regime[e]] + residual[e]
a[e] = exp(-alpha*t[e]); d[e] = 1-a[e].
```

Choose a subset of free mean parameters and add a common shift `delta` to them.
A root with an independent Normal prior is another eligible mean parameter.
Propagate weights in preorder:

```
w[root] = 1 if the free prior root is selected,
          or if its tied optimum is selected; otherwise 0
w[c] = a[e]*w[p] + d[e]*is_selected[regime[e]]
x_new = x + w*delta.
```

Every edge residual is unchanged, even when a parent's shift propagates into a
different or fixed regime. A fixed numeric root has zero weight. An optimum-tied
root has exactly its updated optimum's value. Zero edges are contracted before
sampling and remain exact equalities. Alpha, diffusion and cuts are held fixed.

For selected means `beta[j]` with independent Normal priors `(mu[j], sd[j])`,
the full conditional shift is Normal with

```
precision = sum(1/sd[j]**2)
mean = sum((mu[j]-beta[j])/sd[j]**2) / precision
variance = 1/precision.
```

Its lower bound is the maximum of `(lower[g]-x[g])/w[g]`, and its upper bound
the minimum of `(upper[g]-x[g])/w[g]`, over groups with positive weights. Missing
observations have infinite bounds. These are category constraints on the joint
move, not an approximation to an observed-data likelihood.

Using one selected mean as a pivot, the coordinates are its value, other selected
means minus the pivot, and liabilities minus `w*pivot`. This affine change of
coordinates has determinant one. Consequently there is no Jacobian correction
or Metropolis rejection for these conditional draws. Normal shift calculations
use scaled precisions. Rare representational boundary rounding moves the scalar
shift inward and counts that correction; individual liabilities are never clipped
independently. Unrepresentable support produces an explicit error.

Each sweep performs the original centered updates, one joint draw per free
optimum, one for a free prior root, and a shared draw if at least two mean
parameters are free, followed by the existing cut-gap updates. Combining centered
and innovation coordinates follows the interweaving principle of
[Yu and Meng (2011)](https://doi.org/10.1198/jcgs.2011.203main). The OU-specific
conditional law above is derived here; it does not reuse BM translation formulas.

The work per sweep is O(nodes × number of free mean parameters), with one
node-sized direction vector at a time. No dense covariance is allocated. All-fixed
mean configurations skip these updates without consuming random numbers.

## Execution and correctness gates

- Independent dense linear systems check the direction weights across root
  conventions, regimes, zero edges, and near-BM/saturated alpha values.
- Complete joint-density ratios check the scalar conditional law; independent
  truncated-Normal moments check generated shifts and unchanged edge residuals.
- Both samplers are compared against six independent small-tree posterior
  integration targets and two Gaussian conditioning targets on internal trees.
  These include first/second moments, cross moments, and ancestral probabilities.
- Serial/parallel equality, interrupted warmup/sampling, exact continuation,
  fixed means, sampler changes and corrupted move counters have regression tests.
- Existing BM sampler fixtures and the original OU Gibbs draws/checkpoints remain
  compatibility checks. New joint runs record `threshold-ou-blocked-v1` and
  require the same sampler on resume.

`chain_diagnostics` adds `optimum_joint_updates`, `root_joint_updates`,
`shared_joint_updates`, and `joint_roundoff_corrections`. These include burnin;
they describe exact update counts, not Metropolis acceptance rates. R-hat, ESS,
and ancestral-probability MCSE still determine whether a particular run is useful.

## Frozen comparison design

`threshold_ou_joint_study.py` reuses the original study's independent dataset and
fitting streams. Before looking at new results, it selects datasets 0–5, 98 and
103 for each of the single-optimum and supplied-regime models: 16 datasets, each
fitted by both samplers. The first six include all eight previously extended
failures and four controls. Cases 98 and 103 add declared stress/misspecification
examples, including fixed roots and saturated attraction. This is a targeted
performance comparison, not a new population-wide calibration study.

Quick runs use four chains with 3,000 sweeps and 750 burnin sweeps. Confirmation
runs use four chains with 20,000 sweeps and 5,000 burnin sweeps. Both retain every
post-burnin sweep and every completed/failed outcome. No tuning, prior changes,
or dataset replacement follows the results. Per-fit CPU and wall times include
fitting and coordinate summaries, excluding subsequent reconstruction and disk
serialization. CPU time measures only that task's process with BLAS threads set
to one. Efficiency compares minimum coordinate bulk ESS per fit CPU second;
per-parameter ESS/R-hat and ancestral-probability checks are reported separately.

Fit caches include JSON diagnostics and NPZ parameter draws. Provenance hashes
numerical syntax and the numerical environment; docstring and documentation
changes do not invalidate fits. Scoring uses saved results without refitting.
Bulky caches stay in `/tmp` or another untracked local directory.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_ou_joint_study \
    --stage fit --mode confirmation --jobs 4 --cache /tmp/toytree-ou-joint-confirmation-v1
python -m validation.pcm_inference.threshold_ou_joint_study \
    --stage score --cache /tmp/toytree-ou-joint-confirmation-v1 \
    --output validation/pcm_inference/results-threshold-ou-joint-confirmation.json
```

Use `--mode quick` and a separate cache directory for the smaller budget. A
manifest mismatch requires a fresh cache; existing fits are not overwritten.
No remote execution or publication is required for this local comparison.

## Source and edge-case audit

The comparison froze its numerical source before execution. A subsequent extra
all-zero-tree test exposed integer arrays returned by NumPy's empty `bincount`.
The final model explicitly retains floating weights so fractional root-prior
contributions survive. Both root conventions now pass exact truncated-Normal
checks on a completely contracted tree. For positive-edge trees the cast is an
identity: all 32 selected configuration/kernel pairs reproduce 40-sweep prefixes
exactly before and after this fix. The [source audit](results-threshold-ou-joint-source-audit.json)
records both hashes and a
[reverse patch](fixtures/threshold_ou_joint_confirmation_source.patch) that
reconstructs the comparison source. The original quick/confirmation results are
kept under their actual recorded source versions.

A later score-only hardening also refuses to label missing ancestral diagnostics
as passing when reconstruction fails after fitting. The reverse patch includes
that driver change; it does not change sampling, task selection, or the completed
comparison outcomes.

## Completed comparison

All **32 confirmation fits completed without numerical failures**. The
[confirmation report](results-threshold-ou-joint-confirmation.json) retains every
outcome and the matching parameter summaries. At 20,000 sweeps per chain:

| Check | Original Gibbs | Joint updates |
| --- | ---: | ---: |
| Single-optimum coordinate checks | 2/8 | **7/8** |
| Supplied-regime coordinate checks | 2/8 | **6/8** |
| Coordinate checks, combined | 4/16 | **13/16** |
| Fits passing every ancestral-probability check | 0/16 | 0/16 |
| Individual nonfixed node/category checks passed | 208/896 | **636/896** |

The median ratio of minimum coordinate bulk ESS per fit CPU second is **1.59×**.
Ratios range from **0.60× to 19.48×**; 13/16 comparisons improve on this metric.
Thus the joint sampler earns its place as an optional kernel, but it is not
uniformly faster. The [quick report](results-threshold-ou-joint-quick.json) is
retained separately; its shorter runs are not substituted for confirmation.

The remaining coordinate failures are `single-005`, `regime-003`, and
`regime-005`. All three retain an alpha/log-alpha diagnostic failure (bulk ESS
399 and 298 in the two regime cases; R-hat 1.0115 in the single-optimum case).
The single-optimum case also has failing liability diagnostics. This supports
future work on attraction/liability dependence, without changing the scientific
prior or treating a longer run as a guarantee of convergence.

Ancestral precision improved substantially, but it remains a separate stopping
criterion. The largest **defined** probability MCSE decreased from 0.1055 to
0.0209, and four numerically unvisited/unmoving estimators retain undefined
precision in each sampler. Other probability failures retain their R-hat/ESS
flags. These results do not certify all ancestral probabilities merely because
the coordinate checks pass. Use `max_probability_mcse` with bounded runs and
inspect `probability_diagnostics` for the nodes/categories of interest.

This subset deliberately includes difficult earlier cases, so 13/16 is not a
population-wide convergence rate. It establishes an improvement on the declared
comparison set; the independent density and posterior-integral gates establish
correctness on their analytic targets.

## Integration and documentation

The [integration record](results-threshold-ou-joint-integration.json) reports
**3,375 passing tests and 13 configured skips** across the full suite. The sole
failure was the pre-existing intermittent network-parser gamma-ordering test.
It passed in isolation and reproduced in both the frozen pre-change source and
current source across fresh Python processes (4/8 and 5/8 processes respectively).
No network code was changed. All threshold tests passed, including 16 independent
posterior-reference tests and the additional all-zero-tree cases.

The two OU tutorials executed all 28 code cells successfully. Their nine original
drawing cells are unchanged. Published Markdown and an isolated Zensical build
passed; browser checks at 1,365, 700 and 390 pixels verified the new text, tables,
all nine SVG figures, working section anchors, and absence of page overflow or
math errors. The isolated build leaves the existing development server running.
A short 1,024-tip blocked run also completed; its deliberately small sampling
budget tests execution, not posterior convergence.
