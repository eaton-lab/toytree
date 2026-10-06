# OU threshold simulation, fitting, and reconstruction

Status: completed, 2026-10-03. Simulation, fitting, reconstruction, independent
references, 328 initial study tasks, eight longer runs, executed documentation,
and final integration are complete. The scientific contract below is the
implementation record; outcomes and practical sampling limits are collected in
[README-threshold-ou.md](README-threshold-ou.md).

This extends the [character-model roadmap](character-model-roadmap.md#5-ordered-threshold-traits)
and follows the completed [BM implementation and validation](README-threshold.md).
It implements two scientific extensions, in order:

1. An ordered threshold character whose liability follows a single-optimum OU process.
2. The same model with **supplied incoming-edge regimes**, different optima, one
   shared attraction strength, and one shared diffusion scale.

Both extensions include simulation, posterior fitting, ancestral reconstruction,
independent validation, and executed teaching notebooks. They retain the existing
public method names and return types. BM remains the default. This is a NumPy/SciPy
implementation; the private Pyro work remains separate and adds no dependency.

## Scientific contract

For a branch of duration t in regime r, the liability process is

    dL = alpha * (optimum[r] - L) * dt + sigma * dW.

Its exact transition is Normal(a * parent + b, v), where

    a = exp(-alpha * t)
    b = (1 - a) * optimum[r]
    v = sigma2 * (1 - exp(-2 * alpha * t)) / (2 * alpha).

Use `expm1` or a small-argument series for the differences of exponentials.
At alpha=0 the limiting transition is BM: a=1, b=0, v=sigma2*t.
At t=0 it is an exact identity, including across a change of regime. Never add
jitter or replace a negative duration by zero. A regime change changes the force
acting on liability; it does not instantaneously reset liability to an optimum.

Categories retain the existing `[lower, upper)` convention. An optimum is a
preferred **liability value**, which can lie anywhere relative to the cuts. It is
not a category, a transition rate between categories, or evidence of adaptation
by itself. Alpha has inverse branch-time units; its half-life is `log(2)/alpha`.
The stationary variance of a homogeneous process is `sigma2/(2*alpha)`, but using
that formula to explain alpha does not imply a stationary root distribution.
The supplied-regime use case follows comparative OU models with different
selective environments. [Butler and King (2004)](https://doi.org/10.1086/426002)

Inference continues to fix diffusion to one and the first finite cut to zero.
The remaining cuts are fixed or estimated through positive log gaps, just as in
BM. Simulation can use arbitrary increasing cuts and nonnegative diffusion.
For positive simulation diffusion, convert liabilities, cuts, root and optima by
`(value - first_cut) / sqrt(sigma2)` before interpreting them in fitted units.
Alpha is unchanged by this liability transformation.

### Root conventions: the principal design decision

Add `root_model=None` to fitting and reconstruction. Resolve and record it as
follows; the default depends explicitly on the chosen evolutionary model.

| Inputs | Resolved root convention |
| --- | --- |
| BM, no numeric `root_state`, `root_model=None` | Existing proper Normal root prior. |
| OU, no numeric `root_state`, `root_model=None` | Root equals the global optimum, or the declared root regime's optimum. |
| Numeric `root_state`, `root_model=None` | Root fixed at that liability under either model. |
| `root_model="prior"`, `root_state=None` | Root sampled under the proper Normal prior, independently of optimum priors. |
| `root_model="optimum"`, `root_state=None` | OU root tied to its root optimum. Invalid for BM. |

Reject a numeric root combined with an explicit root model rather than silently
ignoring one argument. Store the resolved values `"prior"`, `"optimum"`, or
`"fixed"` in the result. `"fixed"` is a resolved value, not another public input
needed alongside `root_state`.

The recommended OU default avoids independently estimating an ancestral root and
optimum from contemporary tips. On an ultrametric tree their conditional mean
contributions can be confounded; a proper prior permits posterior inference but
does not make that information come from the observations. The explicit prior
option supports sensitivity analyses and internal/fossil observations. This is
why convergence diagnostics must remain separate from identifiability checks.
[Ho and Ané (2014)](https://doi.org/10.1111/2041-210X.12285)

Conditioning the root at an estimated optimum is a model assumption, not a
stationary random-root model. It sets root variance to zero **conditional on the
optimum**; uncertainty in an estimated optimum still produces posterior root
uncertainty. This parallels the existing continuous OU fitter. A stationary root
option is deferred: it needs a distinct prior contribution, an explicit ancestral
regime interpretation, and separate behavior near alpha=0.

With `root_model="optimum"`, a known root category restricts the root optimum to
that category's interval. Exact zero edges attached to the root impose the same
constraint. This coupling must be included in optimum updates, gap updates, and
ancestral probability calculations.

### Parameter and prior conventions

- A supplied finite `alpha > 0` fixes attraction strength. `alpha=None` estimates
  it. Exact BM fitting uses `model="BM"`, not an OU chain with a point mass at zero.
  The simulator permits alpha=0, and private transition tests exercise that limit.
- A finite `optimum` fixes the single optimum. `optimum=None` estimates it. In the
  regime extension a scalar fixes all optima to that value; a label-keyed mapping
  gives a finite fixed value or `None` for each declared regime. Bare None
  estimates one optimum per regime. Explicit maps must have exactly the required
  labels. No regime-specific cuts, alpha, or diffusion are estimated in this work.
- Existing `root_mean=0`, `root_sd=2`, `log_gap_mean=0`, and `log_gap_sd=1` remain
  unchanged. Root prior keys are active only for the `"prior"` convention.
- Add `log_alpha_mean` and `log_alpha_sd`. The defaults are `-log(T)` and
  `1`, where T is the maximum summed root-to-tip duration, excluding the root's
  own distance. This gives a prior median alpha of `1/T`; equivalently,
  `log(alpha*T)` has a standard Normal prior. It is a tree-scale default, not a
  statement that the data favor that strength. Record T and the resolved numeric
  values. Estimated alpha requires T>0. When alpha is fixed, no tree-scaled
  alpha prior needs to be constructed; record that prior as inactive.
- Add `optimum_mean=0` and `optimum_sd=2` for independent Normal optimum priors.
  Regime models accept scalar prior settings or complete label-keyed mappings,
  avoiding an undocumented positional ordering. These are regularizing priors,
  not a hierarchical regime model.
- Validate every key, mean, SD, mapping and numeric input. Reject boolean numeric
  arguments and nonrepresentable variances. Record inactive values for fixed
  quantities, following the existing prior record, without using them in the
  posterior density. Reject OU-only priors or controls for BM.
- Version the new defaults separately, `threshold-ou-v1`. Preserve the
  current BM prior version and behavior. A fit records all resolved priors,
  fixed parameters, root convention, time scale, and regime assignment.

The alpha prior is continuous on positive values: this fit does not estimate a
posterior probability of BM. Do not attach AIC, DIC, a Bayes factor, or an
observed-data log likelihood to the latent joint posterior density.

For branch-unit invariance at the fitted diffusion scale, multiplying all times
by b requires alpha/b, liabilities/cuts/optima/root times sqrt(b), the same
transformation of their Normal prior means and SDs, and log-gap means increased
by log(b)/2. Shift `log_alpha_mean` by -log(b). The tree-scaled alpha default
follows this change automatically; the default liability priors do not.

## Public signatures

All additions are keyword-only. The subpackage forms below also register as
`tree.pcm.method(...)` with the tree argument omitted. Model names are accepted
case-insensitively, following the existing PCM methods.

```python
simulate_discrete_threshold_trait(
    tree, thresholds, *,
    model="bm", root_state=0.0, sigma2=1.0,
    alpha=None, optimum=None, regime=None,
    state_labels=None, name="X", tips_only=False,
    inplace=False, seed=None,
)

fit_discrete_threshold_mcmc(
    tree, data, nstates, *,
    model="BM", state_labels=None, thresholds=None,
    root_state=None, root_model=None,
    alpha=None, optimum=None, regime=None, priors=None,
    nchains=4, nsteps=10000, burnin=2000, thin=1, seed=None,
    njobs=1, storage_path=None, checkpoint_interval=1000, resume=False,
    sampler="gibbs", max_steps=None, extension_steps=None,
    max_probability_mcse=None, probability_method="conditional",
)

infer_ancestral_states_discrete_threshold(
    tree, data, nstates, *,
    model="BM", state_labels=None, thresholds=None,
    root_state=None, root_model=None,
    alpha=None, optimum=None, regime=None, priors=None,
    nchains=4, nsteps=10000, burnin=2000, thin=1, seed=None,
    njobs=1, storage_path=None, checkpoint_interval=1000, resume=False,
    sampler="gibbs", max_steps=None, extension_steps=None,
    max_probability_mcse=None, probability_method="conditional",
    model_fit=None, inplace=False,
)
```

Simulator specifics:

- Preserve a **fixed numeric generating root**. Random roots are drawn explicitly
  by the caller and passed through `root_state`, as they are now.
- Under OU require a supplied nonnegative alpha. `optimum=None` uses the generating
  root value, matching `simulate_continuous_trait`. Under fitting, None means
  estimate the optimum; explain this simulation/inference distinction.
- With zero diffusion, OU follows the deterministic attraction trajectory; it
  does not necessarily remain at its initial root value. Thresholds still apply.
- Regime inputs control optima in this extension; sigma2 and alpha stay scalar.
  Reuse the current continuous OU generator after strict input resolution.
- Preserve DataFrame output, category/liability column names, absent category
  order, per-feature metadata, RNG behavior, and `inplace` semantics. Add resolved
  OU generating parameters and child-edge regime information to model metadata.
  These are simulated truth, never implicitly fixed by a fitter reading the
  category Series.

The fitting data contract remains labeled Series, one-column DataFrame, or a node
feature name. Keep missing tips and internal nodes, observed internal categories,
exact node identity alignment, and rejection of ambiguous or duplicate identities.
No anonymous positional observations are introduced.

For reconstruction with `model_fit`, use its saved configuration and parameters
without refitting. Keep the existing reuse convention: default-valued fitting
arguments do not override the supplied result, and explicitly nondefault conflicts
raise. Recheck aligned observations, topology, branch lengths, and the resolved
regime map against the fingerprint. `regime=None` on reuse means use the saved
map, not infer a new one from mutable node features.

### Supplied-regime convention

`regime` is a feature name or identity-labeled Series. A nonroot node's label
applies to its incoming edge. Every incoming edge needs a label, including zero
edges. Labels remain homogeneous strings or integers; record their deterministic
order and the resolved child-index map. No latent regime estimation is implied.

For the optimum-root convention, the root node must also have a regime label.
For a fixed or prior root its label is not required. There is no extra
`root_regime` argument duplicating this information. Reject an unused supplied
optimum key and a free optimum with no possible influence on any observation or
root constraint. A regime occurring only on zero edges does not supply duration
information; if it defines the root optimum its role is explicitly ancestral.

For less obvious mean-design deficiencies, report a separate identifiability
record with the affected parameter combinations and numerical rank at stated
alpha values. This is a conditional Gaussian mean-design check, not a claim that
full rank proves identifiability or precise estimation from categories. Preserve
prior-supported but poorly informed fits and flag their interpretation.

## Numerical implementation

The current BM implementation contains BM-specific conditional weights,
translation identities, two-array persistence, and fixed-weight probability
calculations. OU requires changes in all four areas; simply changing simulation
or a covariance formula would be incomplete.

| Area | Implementation |
| --- | --- |
| `sim/sim_discrete_threshold.py` | Extend validated generation and metadata, keeping the explicit BM path unchanged. |
| `traits/_threshold_model.py` | Reuse/factor alignment, cut validation and zero-edge grouping without changing BM numerical operations or fingerprints. |
| New `traits/_threshold_ou_model.py` | Affine transitions, root conventions, parameter resolution, sparse local conditionals, joint density and optimum conditionals. |
| New `traits/_threshold_ou_sampler.py` | OU updates and explicit sampler state, with a model-specific execution dispatch. |
| `traits/_threshold_execution.py` | OU process draws, versioned manifests, checkpoints, tuning state and replay; preserve the current BM store route. |
| `traits/_threshold_probabilities.py` | Evaluate OU conditional probabilities using each draw's own process parameters and cuts. |
| `traits/fit_discrete_threshold_mcmc.py` | Dispatch, result metadata/views, summaries, bounded stopping and reconstruction reuse. |

Use tree topology and local edge contributions in production. Do not form or
invert all-node covariance matrices during each MCMC sweep. Dense matrices are
independent small-tree references only.

For an edge with residual `child - a*parent - b` and variance v, its precision
contributions are `Qpp += a*a/v`, `Qcc += 1/v`, `Qpc -= a/v`; its linear terms
are `hp -= a*b/v` and `hc += b/v`. A free Normal root prior adds its own precision
and linear term. Derive stable normalized local versions for the production
conditionals. Validate these against a separately assembled dense Gaussian law.

OU sampling will initially use the existing `sampler="gibbs"` option as a
**Metropolis-within-Gibbs** algorithm:

1. Update liability groups with exact truncated Gaussian conditionals using the
   current alpha and optima. Exclude the root group when it is fixed or tied.
2. Update free optima from their Gaussian conditionals. A root optimum may require
   truncation from observed categories on its zero-edge group. With regimes,
   account for coupling introduced by tying the root to one optimum; independent
   priors do not imply independent conditional draws.
3. Update estimated alpha by a symmetric random walk in log(alpha), evaluating
   the full density including transition variance normalizers and the stated
   prior in log-alpha coordinates. Use burnin-only proposal-scale tuning, with
   its exact state checkpointed and frozen before retained draws.
4. Update free log gaps under the observation constraints and their proper priors.
   Keep parameter, liability and cut draws paired after a completed sweep.

Preserve the public meaning of a sweep and report alpha proposals/acceptances,
invalid proposals, and tuning. Derive and test the density in its actual sampling
coordinates, including every required Jacobian. Reject nonfinite proposals without
clipping parameters or changing the model; distinguish recoverable proposals from
an invalid current chain state.

Do **not** reuse BM root/subtree translations or the simplified joint shift ratio:
OU drift changes their likelihood contributions. Initially reject `sampler="blocked"`
for OU with a clear explanation; it remains supported for BM. General OU joint
moves are a later performance milestone, justified by correctness and efficiency
studies rather than added preemptively.

### Results, reconstruction, and storage

Keep `PCMDiscreteThresholdMCMCFitResult` and the reconstruction dictionary.
Add `model="threshold-OU"`, resolved `root_model`, `regime_labels`, the child-edge
regime map, fixed/free parameter declarations, and an identifiability record.
Provide `alpha_draws` of shape `(chain, draw)` and `optimum_draws` of shape
`(chain, draw, regime)`, with one optimum column in a homogeneous model. They
can be views of one named process-parameter array. Record labels and units;
never require a caller to guess a parameter-axis order.

Extend `parameter_summary` and `converged` to include sampled log-alpha, displayed
alpha and every free optimum, as well as existing quantities. A root tied to an estimated optimum is derived,
not fixed. A supplied parameter has zero sampling uncertainty and undefined
R-hat/ESS, following the current convention. Half-life summaries are computed
from transformed **draws**, not by inverting posterior mean alpha. Report a short
repr with model, state count, optional regime count, complete and converged.

Both ancestral estimators must integrate over paired alpha/optimum/root/cut draws.
The conditional estimator computes each node's conditional mean and variance with
that draw's OU parameters. Process draws must be read in bounded chunks, without
allocating a draws-by-nodes-by-nodes tensor. A tied root is deterministic given its
optimum draw, so classify that paired value against its cuts; do not assign it an
artificial Gaussian conditional variance. Its marginal uncertainty can still be
substantial. Preserve ordered state metadata for stored probability tuples.

Give OU an explicit sampler/store version and include all new parameters, priors,
root conventions and regimes in fingerprints. Persist process draws, current
parameters, proposal scale/tuning state, counters and RNG state atomically with
liabilities and cuts. Serialize parameter vectors with their ordered, typed label
values so integer regime labels do not become strings through JSON object keys.
Test interruption in both warmup and sampling. A legacy BM
run must remain BM on resume; an incompatible OU run must never be silently
migrated or resumed under another model. Preserve seeded BM fixtures and its
existing checkpoint protocol rather than building a new legacy metadata layer.

## Independent validation and acceptance gates

Run exact mathematical checks before recovery studies. Generate references
without using the production covariance, transition or threshold-assignment
helpers. Retain existing BM fixtures as regression gates.

### Deterministic and simulation checks

- Independently assembled Gaussian means, covariance, precision, joint densities,
  one-node conditionals and optimum conditionals, including cross moments.
- Exact two-edge composition and equivalence when splitting an edge with the same
  regime; correct behavior when its two pieces have different regimes.
- Zero/short/long edges; weak and strong alpha; non-ultrametric, balanced,
  asymmetric and multifurcating trees; all supported root conventions.
- Private alpha=0 and near-zero kernels recover BM. Default public BM seeded
  draws, output metadata and checkpoint replay remain unchanged.
- Identified liability transformations and branch-unit transformations, with
  priors transformed explicitly. Swapping regime labels with their parameters
  leaves the law unchanged; one supplied regime reduces to homogeneous OU.
- Invalid parameters, missing/duplicate identities, conflicting declared orders,
  zero-edge observation conflicts, regime-map errors and numeric overflows.
- Full public simulator tests compare node means, variances, cross-node covariance,
  category frequencies and paired-category probabilities with independent Gaussian
  integrals. Include arbitrary cuts, zero diffusion, missing category realizations,
  `tips_only`, `inplace`, integer/SeedSequence/Generator seeds, and regime changes.
  Use prespecified Monte Carlo error allowances and retained independent streams.

Small, well-conditioned Gaussian targets should agree at approximately 1e-10
relative / 1e-12 absolute accuracy; use explicitly justified tolerances and
independent high-precision checks for extreme cases rather than relaxing all tests.

### Posterior and ancestral checks

Build deterministic integral references on small stars and trees with internal
branches. Cover fixed OU parameters first, then estimated alpha, one estimated
optimum, estimated gaps, a free prior root, and two supplied optima. Include a
joint estimated-alpha/optimum case and a regime optimum contrast. Integrate
terminal liabilities analytically where possible; integrate the remaining root,
parameter and gap dimensions by independent adaptive quadrature. Store convergence
under increased integration resolution and an error budget for every reference.

Where fixed alpha and cuts make an optimum's Normal prior analytically integrable,
use that separate Gaussian calculation as an additional target. Check root ties
and observed root categories explicitly. Compare posterior means, variances,
cross moments, quantiles and ancestral category probabilities, with autocorrelation-
aware Monte Carlo errors. Set the family of comparisons and acceptance allowances
before running chains; include integration error in those allowances.

Extend the stored R `mvtnorm` references with independently assembled OU Gaussian
laws for fixed parameters and matched fixed/prior roots. Record package versions,
generator code, regime maps and root treatment. Existing R `posterior` diagnostic
fixtures continue to apply to the new parameter arrays. Investigate `phytools::ancThresh`
only for a precisely matched target; its OU option alone does not establish
matching priors or root treatment. No claim of speed or accuracy parity with an R
fitter is a release criterion without that match.
[phytools method documentation](https://rdrr.io/cran/phytools/man/ancThresh.html)

Check conditional and indicator ancestral estimates against the same independent
target. Repeat independently seeded runs to assess their reported MCSE, including
estimated process parameters and rare probabilities. Test no-refit result reuse,
changed regimes/priors/root policies, and the distinction between analytically
fixed probabilities and numerically unvisited categories.

### Execution and empirical studies

Execution gates cover serial versus parallel draws, in-memory versus saved draws,
interruption/resume, bounded extensions, incompatible/corrupt stores, failed chains,
and memory use on large polytomies. All process draws and tuning state participate
in replay assertions. Each chain retains its own mutable model state.

Use a separate OU study driver with `--model single|regime|all`,
`--mode quick|confirmation`, and `--stage fit|score|both`, following the existing
validation runner conventions. Cache tasks individually with numerical source,
configuration, reference version and seed provenance. Documentation edits must not
invalidate fits, and score-only runs must never refit. Use `SeedSequence` children
for independent generation, fitting and repeated MCSE studies.

Prespecified study sizes, frozen before confirmation:

| Study | Purpose and size |
| --- | --- |
| Quick | 16 single-optimum and 16 supplied-regime datasets; benchmark cost and diagnose implementation/mixing problems. |
| Single-optimum confirmation | 128 datasets: 64 prior-generative calibration, 32 fixed-truth recovery, 32 prespecified difficult/misspecified cases. |
| Supplied-regime confirmation | The same 128-dataset structure with independent streams, including repeated and poorly replicated regimes. |
| Prior sensitivity | A prespecified 32-dataset subset per extension, refit with an alternative alpha/optimum prior. |
| Scaling | Small repeat panels at 256 and 1,024 tips, measuring runtime/memory separately from convergence. |

The scenario manifest crosses the relevant root conventions, tree shapes, binary
and multi-gap traits, near-BM/strong attraction, weak contrasts, missing/internal
observations, absent categories, and rescaled units. Include single-clade regimes
and repeated environments on independent parts of the tree. Do not choose seeds
or omit datasets because their fits are difficult.

Start budget planning at four chains, 20,000 sweeps, 5,000 burnin and thin=1;
freeze the actual budget after the quick cost benchmark and before inspecting
confirmation outcomes. Score fixed-budget results for all datasets. Separately
extend failed checks up to a prespecified cap, initially proposed as 80,000 sweeps,
and retain both the initial and extended outcomes. Report failures, R-hat/ESS,
ancestral MCSE, prior sensitivity, bias, RMSE, credible-interval coverage,
calibration ranks and runtime. Stronger model complexity need not improve
ancestral reconstruction on every simulated dataset. Weak information is a
scientific result, not justification for hiding a fit.

Before any substantial remote run, supply the exact frozen commit/branch or
isolated worktree, environment, task manifest, resource budget, launch command,
fit/score commands and return-sync instructions. Do not switch the user's dirty
working tree or silently push it to make a remote run possible. Keep bulky draw
caches untracked and compact reports/reference fixtures tracked.

## Documentation delivery

Keep the user's revised BM page as the foundations tutorial. Its tree drawing,
main simulation/fit and trace design remain the visual reference. The recently
added `log_gap` diagram and simplified later examples stay on that page.

| Notebook/page | Content |
| --- | --- |
| `pcm-fit-discrete-threshold.ipynb` | Existing BM tutorial; add brief model-selection guidance and links only when OU pages are ready. |
| New `pcm-fit-discrete-threshold-ou.ipynb` | Main single-optimum simulation, tree with categorical and liability annotations, OU fitting, alpha/half-life/optimum interpretation, chains and ancestors. Smaller fixed-alpha and prior-sensitivity demonstrations. Explain the root assumption before fitting. |
| New `pcm-fit-discrete-threshold-regime.ipynb` | A supplied two-environment map with repeated regimes; plot edges, tip categories and liability before fitting. Interpret optima and their posterior contrast, then reconstruct ancestors. A smaller example shows why a regime confined to one clade is less informative. |
| `pcm-simulate-discrete-threshold.ipynb` | Retain the concise BM foundation; add compact homogeneous and supplied-regime OU demonstrations, with explicit generating root/optima and links to fitting. |
| `pcm-asr-discrete-threshold.ipynb` | Shared reconstruction concepts, uncertainty and probability precision; add a small OU reuse example and links rather than duplicate both full fitting tutorials. |

Under discrete models, replace the single threshold navigation entry with
`ordered threshold characters` containing `BM and foundations`, `OU attraction`,
and `supplied OU regimes`, once the associated pages execute. Simulation and
reconstruction retain their existing navigation locations.

Every new page uses the agreed didactic style: biological question, a main worked
example, smaller examples, interpretation, a concise evidence-based validation
section, and cited references. Use native Toyplot canvas rendering, the established
tree/trait annotation methods, readable comments and whitespace, and contained
scrollable tables. Avoid claiming that alpha measures a CTMC transition rate or
that a fitted optimum by itself establishes selection. Explain uncertainty from
estimated OU parameters separately from assumptions fixed by the caller.

Publish each Markdown page from a freshly executed notebook only after its
implementation and validation gates pass. Inspect desktop and narrow layouts,
run the documentation build, and verify links. Do not publish empty placeholders
or present proposed signatures as already supported APIs.

## Ordered implementation milestones

1. **Contract and baseline.** Review the proposed root/default-prior decisions;
   capture the current test and notebook baseline without disturbing manual edits.
   Freeze BM draw/checkpoint fixtures and document resolved parameter units.
2. **OU foundation and generation.** Implement stable affine transitions,
   fixed-parameter OU model calculations, strict simulation inputs and metadata.
   Pass independent Gaussian and full simulation-path checks.
3. **Single-optimum posterior.** Implement optimum/root coupling, alpha updates,
   gap/liability updates and summaries. Pass independent posterior integrals before
   extending to regimes. Keep unsupported OU blocked moves explicit.
4. **Complete OU execution and reconstruction.** Add process storage, resume,
   parallel chains, probability estimation and bounded checks. Pass replay,
   ancestral reference and MCSE tests; run the single-optimum confirmation study.
   Publish the executed OU tutorial and focused simulation/ASR updates.
5. **Supplied regimes.** Add optima maps, root-regime resolution, per-optimum priors,
   contrast summaries and identifiability diagnostics. Pass homogeneous reduction,
   parameter-label invariance and independent regime posterior/simulation checks.
6. **Regime evidence and integration.** Complete the regime confirmation and
   scaling studies, publish its tutorial and finalized navigation, execute affected
   notebooks, build docs, and run the full test suite with no new baseline failures.

Each implementation milestone should form a coherent reviewable change with
focused tests and a recorded outcome. Stop the progression if an exact target
fails; do not proceed to a larger recovery study in place of correcting it.
Empirical mixing failures remain visible and determine whether to add a later
sampling improvement before recommending the model for those cases.

Out of scope: hidden/estimated regimes, within-edge regime-switch histories,
regime-specific diffusion or alpha, observation error/misclassification,
multivariate liabilities, uncertain trees, model-evidence estimators, a stationary
root option, and a public Pyro backend. These can build on the resulting model and
execution interfaces after the two requested extensions are validated.

## References

- Revell, L. J. (2014). [Ancestral character estimation under the threshold model
  from quantitative genetics](https://doi.org/10.1111/evo.12300). *Evolution*,
  68, 743–759. Threshold-model motivation and ancestral inference.
- Butler, M. A. and King, A. A. (2004). [Phylogenetic comparative analysis: a
  modeling approach for adaptive evolution](https://doi.org/10.1086/426002).
  *The American Naturalist*, 164, 683–695. Supplied-regime OU models.
- Ho, L. S. T. and Ané, C. (2014). [Intrinsic inference difficulties for trait
  evolution with Ornstein–Uhlenbeck models](https://doi.org/10.1111/2041-210X.12285).
  *Methods in Ecology and Evolution*, 5, 1133–1146. Root/optimum identifiability
  and the limits of information supplied by a tree.
- [phytools `ancThresh` documentation](https://rdrr.io/cran/phytools/man/ancThresh.html).
  Existing OU threshold support to investigate for matched reference targets;
  this plan makes no implementation-parity claim.
- The existing [BM validation record](README-threshold.md) links the diagnostic,
  truncated-normal, conditional-probability and calibration references that also
  apply here.
