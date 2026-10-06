# Character-evolution models: implementation roadmap

Status: completed for the specified v1 model structures, 2026-09-14. Hidden-rate CTMC simulation, fitting
and reconstruction are implemented, with a completed confirmation study and
a dedicated executed page. Supplied-regime BM/OU implementation, Gaussian/R gates, recovery studies,
and its dedicated executed page are also complete.
Correlated binary CTMC implementation, exact/R gates, confirmation recovery
and bootstrap studies, oracle diagnostics, and its executed dedicated page
are complete within their documented limits. The calibration pilot does not
establish general Type-I error control or a universal reconstruction advantage.
Multivariate BM/scalar-OU/diagonal-OU fitting and reconstruction now pass
independent Gaussian and matched mvMORPH gates; its 448-dataset confirmation
study, independent ancestral audit and dedicated executed page are complete.
Ordered threshold BM simulation, posterior fitting and reconstruction are now
implemented. Gaussian integrals, matched R diagnostic/rectangle references and
focused tests pass, and its dedicated executed documentation is published. The
384-dataset threshold confirmation study and independent archive audit are complete;
300 datasets passed the mixing rule and every numerical run completed. The
final documentation refresh is executed, visually inspected and built.
Integration passed 2,421 tests with no failures.
See the [implementation record](README.md#character-model-implementation-progress)
for current validation evidence and milestone status.
Each stage was implemented and validated separately before starting the next
model family. Existing methods retain their names, signatures,
return types, state ordering, and numerical conventions.

The later [OU threshold extension](README-threshold-ou.md) adds single-optimum
and supplied-regime liabilities to the existing threshold simulator, fitter and
reconstruction methods. Its scientific conventions and validation are recorded
separately from the initial BM milestone above.

## Implementation order

| Priority | Model family | Main question | Generative partner |
| --- | --- | --- | --- |
| 1 | Hidden-rate discrete CTMC | Does unobserved rate heterogeneity change support for ancestral character states? | New hidden-state simulator, returning both character and hidden states. |
| 2 | Continuous BM/OU with supplied branch regimes | Do known environments or clades have different diffusion rates or optima? | Reuse `simulate_continuous_trait`, which already accepts regimes and optima. |
| 3 | Correlated discrete characters | Does the transition rate of one character depend on the state of another? | New paired-character wrapper around a compound CTMC. |
| 4 | Multivariate BM, then OU | How do correlated continuous traits inform one another's ancestors? | Reuse `simulate_multivariate_continuous_trait`. |
| 5 | Ordered threshold traits | Could observed categories arise by thresholding an evolving continuous liability? | New threshold simulator using the continuous simulator. |

Hidden-rate models have the strongest immediate connection to the request for
more flexible discrete reconstruction. They are phylogenetic hidden Markov
models: a CTMC evolves on a tree in a space of observed-character states and
unobserved rate regimes. They are not sequence-position HMMs. Adding hidden
regimes can improve a misspecified homogeneous model, but it also introduces
weak identifiability and local optima. Published corHMM work motivates testing
this extension; it does not establish that it will improve every ToyTree
reconstruction. [Beaulieu et al. (2013); Boyko & Beaulieu (2021)](#references)

## Shared API and implementation decisions

The signatures below specify the implementation targets. Hidden-rate, supplied-regime,
correlated-binary and multivariate signatures are implemented and validated
for their documented structures and limitations. Threshold signatures are also
implemented, with dedicated executed documentation and completed empirical
confirmation studies for the stated model structures and limitations.
They show the
subpackage form `toytree.pcm.method(tree, ...)`; the same methods should be
registered as `tree.pcm.method(...)`, omitting `tree`. New optional controls
are keyword-only. Keep the existing vocabulary: `data`, `model`, `params`,
`state_labels`, `root_prior`, `regime`, `inplace`, `tips_only`, and `seed`.

Fit methods return family-specific result objects with the established ML
fields where meaningful: `model`, `log_likelihood`, `nparams`, `nobs`,
`converged`, `optimizer_message`, iteration/evaluation counts, and `boundary`.
Store complete model configuration, parameter units, state/trait ordering,
root treatment, optimizer starts, and active constraints. Reconstruction
methods return `{"model_fit": result, "data": node_dataframe}`, with extra
covariance/posterior entries only where needed. Rows use integer node indices.
Do not replace the existing fit-result hierarchy or force Bayesian output to
pretend to be an ML fit.

New reconstructors accept keyword-only `model_fit=None`. With None they fit
using the displayed arguments, following current reconstruction wrappers.
With a supplied result they reuse its parameters and configuration without
refitting. The result must retain a reproducible fingerprint of topology,
branch lengths, aligned observations, observation error and root information.
Reject incompatible data/tree inputs and explicit nondefault configuration
conflicts. Default-valued fitting arguments are ignored on this reuse path;
only reconstruction output controls apply. Document that rule explicitly.
Fitting and conditioning also need separate internal fixed-parameter functions
for exact tests and study scoring. Extending existing reconstructors with a
reuse option can be a later backward-compatible change, not a prerequisite.

Labeled Series/DataFrames align by exact node identity, independent of row
order; duplicate aliases and ambiguous identities are errors. Strings name
node features where one trait is expected. For multivariate/paired data,
accept a labeled DataFrame or a sequence of distinct feature names. Do not
silently assign anonymous arrays to nodes in these new interfaces. Finite
nonnegative branches are required; zero branches are exact identity or
zero-innovation transitions. Never clamp negative lengths or conceal singular
Gaussian models with adaptive jitter.

Discrete missing observations are integrated out; observed internal states
constrain the likelihood. Partially observed paired characters constrain only
the observed component. Continuous-regime v1 requires complete finite tips;
multivariate v1 also starts with complete tips and later adds explicitly tested
entrywise missingness. Known errors, where offered, are absolute standard
errors in the original trait units. No implicit root-height normalization is
introduced into these evolutionary models. PGLS's existing normalization
remains specific to PGLS.

All new simulators consume the existing RNG contract: integer,
`numpy.random.Generator`, `numpy.random.SeedSequence`, or None; a Generator
advances in place. Fitters with random restarts and MCMC use that contract too.
Parallel studies derive independent task streams from stable task identities.
An integer seed must reproduce a task regardless of worker count or suite
selection. Preserve simulator truth separately from fitted observations.

ML comparison tables must retain failed fits and exclude them from normalized
weights. Count independent estimated parameters after equality constraints;
fixed rates and fixed root priors add no parameters. Do not lower the nominal
parameter count merely because a boundary makes a parameter unidentified;
flag the resulting failure of ordinary regularity assumptions. Use AIC only on the same
observed dataset and likelihood convention. Record the chosen `nobs` convention
for AICc; its finite-sample correction is not a guarantee for one phylogenetically
correlated character. Likelihood-ratio tests at hidden-state/rate boundaries
require a calibrated bootstrap; do not assume a usual chi-square reference.

## 1. Hidden-rate CTMC

### Implemented methods

```python
fit_discrete_hidden_ctmc(
    tree, data, nstates, model="ER", *, nhidden=2, hidden_model="SYM",
    fixed_rates=None, root_prior=None, state_labels=None, hidden_names=None,
    nstarts=10, max_iter=1000, bounds_rates=None, seed=None,
)

infer_ancestral_states_discrete_hidden_ctmc(
    tree, data, nstates, model="ER", *, nhidden=2, hidden_model="SYM",
    fixed_rates=None, root_prior=None, state_labels=None, hidden_names=None,
    nstarts=10, max_iter=1000, bounds_rates=None, seed=None,
    model_fit=None, inplace=False,
)

simulate_discrete_hidden_trait(
    tree, nstates, model="ER", params=None, *, nhidden=2, hidden_model="SYM",
    root_prior=None, state_labels=None, hidden_names=None, name="X",
    tips_only=False, inplace=False, seed=None,
)
```

`model` is ER/SYM/ARD **within each hidden regime**; each regime has its own
observed-character rates. `hidden_model` constrains transitions among hidden
regimes and initially shares those rates across observed states. For K observed
states and H hidden regimes, this gives H times the ER/SYM/ARD rate count plus
the hidden transition rate count. For binary observations, H=2, observed ER
and hidden SYM, there are three free rates. This formulation is more explicit
than a free multiplier times a baseline Q, which would otherwise need an
additional scale-identifiability constraint.

Use observed-major compound ordering:
`[(state, hidden) for state in state_labels for hidden in hidden_names]`.
For `(i, h)` to `(j, g)`, allow an observed change only when h=g and i differs
from j, or a hidden change only when i=j and h differs from g. Set simultaneous
observed/hidden changes to zero in v1. The diagonal is the negative outgoing
sum. A tip observed in state i supplies likelihood one to **all** `(i, h)`
possibilities. This is the key difference from treating hidden states as
observed categories. Missing tips supply ones to every compound state.

`fixed_rates` is a `(K*H, K*H)` matrix in compound order: NaN estimates an
allowed entry, a finite nonnegative value fixes it, and prohibited entries
must be zero (or unspecified NaN, resolved to structural zero). Validate
consistency with ER/SYM and cross-observed-state hidden-rate ties. Zero fixed
rates remain exact. `bounds_rates=None` selects documented branch-unit-scaled
positive bounds for free rates, following the current CTMC approach. A supplied
pair sets finite ordered positive bounds per branch-time unit. Preserve fixed
zeros independently of these search bounds. Report all search endpoints;
free zero-rate boundaries should be assessed through explicitly constrained
nested models, not falsely claimed as evaluated by positive log-space search.

For simulation, `params` is required and is a mapping containing
`observed_rates` of shape `(H, K, K)` and `hidden_rates` of shape `(H, H)`.
Both contain **direct rates**, not normalized relative rates; diagonals are
ignored and rebuilt. Validate all ties against `model` and `hidden_model`.
Do not sample undocumented generating parameters when `params=None`. A fit
result's `simulation_params` must supply this exact mapping for reuse.

`root_prior` is a fixed joint vector of length K*H, or the explicit string
`"stationary"` if a unique stationary distribution exists. For these new
hidden methods, None resolves to a documented uniform **joint** prior. This
avoids silently making the root depend on unidentified rate classes; it differs
from the existing CTMC default and must be visible in the docstring/result.
A known observed root with unknown regime can instead be supplied as internal
evidence, without fixing a hidden label. A one-hot joint prior fixes both.
None of these root probabilities is estimated in v1. Tests reducing H to one
must supply the same root prior to both old and new methods.

Return the fitted compound `qmatrix`, component rate matrices, joint root
prior, observed and hidden labels, compound order, and every start's objective
and status. The observed-character reconstruction follows existing columns
`{name}_anc` and `{name}_anc_posterior`. Add `{name}_hidden_posterior` and
`{name}_joint_posterior` (tuple in recorded compound order); observed marginals
sum joint probabilities over hidden regimes. The simulator returns a stable
DataFrame with observed column `name` and hidden column `f"{name}_hidden"`,
plus parameter/state-order metadata. Reject generated feature-name collisions.
Use `simulated[name]` as fitter input so hidden truth cannot leak into inference.

Hidden labels are exchangeable. Keep input labels for fixed labeled constraints.
For unconstrained fits, optionally canonicalize only for reporting by mean
observed exit rate per regime; record the permutation of Q, root priors and
posteriors, and retain ambiguity when rates tie. A label called "fast" must not
claim every transition is faster. Compare fits up to compatible hidden-label
permutations. Never use simulation truth to choose the fitted label assignment
except in explicitly labeled recovery scoring.

### Implementation stages and gates

1. Extract reusable fixed-Q pruning/conditioning and a constrained compound-Q
   builder from the current CTMC machinery without changing ER/SYM/ARD behavior.
   Add independent enumeration on two-state/two-regime trees, missing/internal
   evidence, zero branches, impossible observations, normalization, and joint
   versus marginal tests. H=1 must reduce to current CTMC likelihoods/posteriors.
   Identical observed-rate matrices across regimes should give the homogeneous
   observed likelihood with the appropriately matched root marginal.
2. Implement the generative partner first, checking its transition frequencies
   against independent matrix exponentials and small-tree enumerations. Retain
   hidden truth for recovery scoring; empirical calls need only observed data.
3. Add constrained multistart optimization, explicit fixed-rate cases, result
   diagnostics and fit reuse. Include absent states, tiny rates, saturation,
   tied regimes, reducible Q, reordered labels, polytomies and time rescaling.
   Expose nonconvergence; do not discard unsuccessful starts from diagnostics.
4. Add reconstruction and a visual notebook: observed tips, observed-state pies,
   hidden-regime pies, then comparison with ordinary CTMC. A hidden regime is a
   statistical explanation of rate variation, not an identified mechanism.
5. Generate matched **corHMM** fixtures for fixed-parameter likelihood and both
   joint and observed-marginal posteriors. Record versions, Q constraints, root
   prior, compound order, units and hidden-label mapping. Compare optimized
   objectives separately from optimizer defaults and nonunique parameter sets.
6. Study absent, weak and strong heterogeneity with independent generators.
   Report convergence, start disagreement, parameter bias/RMSE, ancestral
   misclassification, log score, Brier score and probability calibration,
   stratified by node depth. Include cases generated outside the fitted family.
   Higher likelihood or more concentrated pies alone are not success criteria.

Full stochastic histories should be a subsequent compatible extension of
`simulate_stochastic_map`, operating on the fitted compound Q and aggregating
hidden-only transitions when presenting observed histories. Preserve its
uniformization and rejection engines. Node-state simulation/reconstruction
must not be advertised as complete branch-history sampling.

## 2. Continuous BM/OU with supplied regimes

### Implemented methods and simulation pairing

```python
fit_continuous_regime_ml(
    tree, data, regime, model="BM", *, shared=None, root_state=None,
    y_stderr=None, bounds_alpha=(0.0, 20.0),
    nstarts=10, max_iter=1000, seed=None,
)

infer_ancestral_states_continuous_regime_ml(
    tree, data, regime, model="BM", *, shared=None, root_state=None,
    y_stderr=None, bounds_alpha=(0.0, 20.0),
    nstarts=10, max_iter=1000, seed=None, model_fit=None, inplace=False,
)

# Already available; no separate regime simulator is needed:
simulate_continuous_trait(
    tree, model="bm", params=1.0, root_state=None, name="X",
    tips_only=False, regime=None, inplace=False, seed=None, *, optimum=None,
)
```

Keep the simulator's existing child-node keyed edge convention: a regime
stored on a node applies to the **incoming edge**. Require a regime for every
nonroot edge and reject unknown or duplicate identities. In v1 each edge has
one supplied regime; it is not inferred and cannot switch partway along an
edge. Fractional branch histories can be added later with explicit segment
validation. Do not add clade detection or latent regime search to this stage.

BM estimates a diffusion rate per regime and a shared ancestral mean unless
`root_state` fixes it. OU starts with regime-specific optima and shared alpha
and diffusion, the interpretation motivated by comparative OU regime models.
[Beaulieu et al. (2012)](#references) `shared=None` therefore resolves to `()`
for BM and `("sigma2", "alpha")` for OU. Explicit tuples select parameters
shared across all regimes; the legal names are `sigma2` for BM and `sigma2`,
`alpha`, `optimum` for OU. Validate unknown names. First release those two
default structures and the fully shared reduction; release other sharing
patterns only with their own identifiability checks and recovery evidence.
The docstring must enumerate the actually implemented patterns.

The BM root with None is a fitted shared mean. For OU with None, condition
at the fitted optimum of a declared root regime, using the root node's regime
label; therefore require that label in this case. With numeric `root_state`,
condition at the supplied value. Do not introduce an unannounced stationary
root variance. Return the resolved convention and root regime. A future
random-root option needs its own covariance equations and tests.

Use exact edgewise affine Gaussian transitions `child = a * parent + b + noise`
and compose them along paths. BM has a=1, b=0 and variance=sigma2*t. OU has
`a=exp(-alpha*t)`, `b=optimum*(1-a)`, and the stable integrated diffusion
variance. Alpha zero must reduce continuously to BM, with the optimum then
unidentified. Record parameter design rank and inactive optima rather than
reporting precise estimates for parameters that disappear at a boundary.
`y_stderr` adds known absolute observation variances; it does not turn
observations into latent process variance.

Return a regime-indexed parameter table and actual independent parameter
count, plus `{name}_anc`/`{name}_anc_var` reconstruction columns. Conditional
root variance is zero. Observed tips have nonzero latent-state uncertainty
when measurement error is positive. Simulator `params` maps regimes to sigma2
or `(sigma2, alpha)`, and its `optimum` maps regimes to optima; a fitted result
should expose `simulation_params` and `simulation_optimum` in this format.

### Implementation and validation

Implement BM first, then shared-alpha/shared-diffusion OU, then additional
sharing patterns. Use independent dense path-composition calculations for
likelihoods and all-node Gaussian conditioning. Test a single regime against
the current BM/OU conventions, two-edge analytic means/variances, zero branches,
near-BM limits, measurement errors, rescaling, non-ultrametric trees, and
unidentifiable regimes on poorly informative edges. All-node matrices should
be built only for reconstruction.

Generate reference fixtures with **OUwie** for precisely supported matching
parameter/root conventions, documenting any unsupported comparison rather
than substituting different defaults. Treat fixed-parameter agreement and
optimized-fit agreement separately. Simulate with the existing regime
simulator and independently composed transitions; measure diffusion/optimum
recovery, boundary frequency and ancestral interval coverage. Include regimes
with little branch duration or few independent occurrences, where the data
may not distinguish their parameters.

## 3. Correlated discrete characters

### Implemented methods

```python
fit_discrete_correlated_ctmc(
    tree, data, model="dependent", *, state_labels=None, fixed_rates=None,
    root_prior=None, nstarts=10, max_iter=1000, bounds_rates=None, seed=None,
)

infer_ancestral_states_discrete_correlated_ctmc(
    tree, data, model="dependent", *, state_labels=None, fixed_rates=None,
    root_prior=None, nstarts=10, max_iter=1000, bounds_rates=None, seed=None,
    model_fit=None, inplace=False,
)

simulate_discrete_correlated_trait(
    tree, model="dependent", params=None, *, state_labels=None,
    root_prior=None, names=("X1", "X2"), tips_only=False,
    inplace=False, seed=None,
)
```

Begin with **two binary characters**, the interpretable Pagel-style model;
more states/characters are a later extension, not implicit v1 support.
[Pagel (1994)](#references) `data` has two ordered columns or names two node
features. `state_labels` maps each trait name to its two ordered labels.
Compound ordering is the Cartesian product in trait-column order. Return
both this ordering and the individual orders; never encode a pair through
ambiguous concatenated strings.

The independent model has four directional rates: a forward and reverse
rate for each trait. The dependent model has eight: each directional rate
can differ according to the other character's current state. Only one
character changes at a time; diagonal two-character changes are structural
zeros. These are restrictions on a four-state CTMC, not hidden regimes.
A missing value in one trait leaves both compatible compound states possible.
Known internal pairs or components are evidence with the same rule.

Use the hidden-stage constrained-Q machinery with distinct model validation.
Here `fixed_rates` is a 4-by-4 matrix of direct fixed rates/NaNs, constrained
by the model; simulator `params` is the direct 4-by-4 off-diagonal rate matrix.
`root_prior` is joint, with None explicitly uniform and `"stationary"`
requiring a unique stationary distribution. To compare independent and
dependent evolution, hold the same root prior or its same documented resolution
rule. An independent transition process with a correlated joint root prior
need not give a product likelihood; tests of factorization must use a product
root prior. Return fitted joint Q, per-trait marginals, joint node posteriors,
and the meanings/units of the eight conditional rates.

The simulator returns a two-column DataFrame with state order and Q metadata.
It can reuse exact compound-state transition simulation, but its wrapper
must validate independent/dependent constraints and unpack joint states.
The output naturally supplies `data` for the fitter. No need to introduce
another public general-purpose Q constructor for this initial workflow.

### Validation and teaching example

Enumerate likelihoods and joint/component posteriors on small trees, with
partial missingness and internal evidence. Under independent transitions and
a product root prior, match the sum of two single-character log likelihoods
and the product posterior. Check forbidden simultaneous changes, exact fixed
zeros, asymmetric directions and label permutations. Generate matched
**phytools `fitPagel`** likelihood/rate fixtures and, where its underlying
reconstruction supports the exact convention, separate joint-state ancestral
fixtures. Do not claim posterior validation from a test of a model-selection
statistic alone.

Use independent and dependent simulations with both balanced prevalence and
rare states. Report false-positive/power diagnostics for a parametric-bootstrap
comparison, interval/calibration diagnostics where provided, and sensitivity
to shared phylogenetic history. A fitted dependency is an evolutionary rate
association, not evidence of a causal direction. The notebook should draw
two tip-tile columns, compare model support, and show joint and marginal
ancestral probabilities.

## 4. Multivariate continuous BM, followed by OU

### Implemented methods and existing generative partner

```python
fit_multivariate_continuous_ml(
    tree, data, model="BM", *, error_cov=None,
    root_states=None, selection="scalar", bounds_alpha=(0.0, 20.0),
    nstarts=10, max_iter=1000, seed=None,
)

infer_ancestral_states_multivariate_continuous_ml(
    tree, data, model="BM", *, error_cov=None,
    root_states=None, selection="scalar", bounds_alpha=(0.0, 20.0),
    nstarts=10, max_iter=1000, seed=None, model_fit=None, inplace=False,
)

# Already available; preserve this method and its generative scope:
simulate_multivariate_continuous_trait(
    tree, model="bm", params=None, root_states=None, names=None,
    tips_only=False, regime=None, inplace=False, seed=None, *,
    optimum_states=None,
)
```

For p traits, BM estimates a root mean vector and a symmetric positive-definite
p-by-p diffusion matrix R. Use a Cholesky parameterization, but report R and
trait correlations in the original column order. A singular empirical scatter
matrix or too many traits for the independent information in the tree should
produce a rank/identifiability diagnostic; do not silently regularize it.
`root_states` fixes the root vector when provided; otherwise estimate it.

Start OU with `selection="scalar"`, A=alpha*I, and a shared optimum vector.
None for `root_states` conditions the root at the fitted optimum vector,
matching the current single-trait convention. A supplied root is fixed and
can differ from that optimum. Add `selection="diagonal"` only after separate
validation, permitting trait-specific nonnegative attraction. At this stage
reject other values and nondefault OU-only options for BM. A fully general
nonsymmetric selection matrix requires stable matrix parameterization and a
separate identifiability study; the simulator's ability to generate it is not
a promise that the first fitter can estimate it.

`error_cov` is an optional mapping from observed tip identities to p-by-p
known measurement covariance matrices in squared/cross-trait units. Validate
symmetry, PSD, completeness, identity uniqueness, and trait order. It allows
correlated observation error without overloading a univariate `y_stderr`
argument. With known error the implemented fitter also permits PSD diffusion,
including exact zero and lower-rank boundaries, when observed covariance stays
nonsingular. Nominal parameter counts remain unchanged. Without known error,
diffusion is SPD and singular residual scatter is diagnosed without added jitter.
Mixed exact/noisy data can have an unbounded likelihood; diagnosed unconstrained
exact-tip scatter raises instead of producing a spurious finite optimum.
Complete finite tip traits come first; entrywise missingness can
later select observed elements of the block Gaussian distribution.

Reconstruction `data` contains `{trait}_anc` and `{trait}_anc_var` for each
trait. Also return `node_covariance`, a mapping of node index to a labeled
p-by-p conditional covariance matrix; marginal variances alone would lose the
main multivariate information. Do not allocate a covariance over all pairs
of ancestral nodes unless a later joint-history operation requests it.
Return root means, optima, R and A with trait labels. Simulator `params=R` for
BM or `(R, A)` for OU already pairs with these fits; preserve its broader
regime and multivariate-EB simulation support without adding those fitters here.

### Implementation and validation

First implement multivariate BM, then measurement error and conditioning,
then scalar OU, then diagonal OU. Use independent Kronecker covariance under
BM, block Gaussian conditioning, and analytic/vectorized edge-transition
references under OU. With diagonal R and matching root conventions, likelihoods
and posteriors must reduce to independent univariate fits. With p=1 they must
match the corresponding current model. With a common scalar alpha the OU
transition covariance reduces to the scalar OU kernel times R.

Verify covariance symmetry/PSD, joint uncertainty, trait relabeling and
rescaling, rank failures, non-ultrametric trees, zero edges and near-BM limits.
Generate matched **mvMORPH** fixtures for fixed-parameter likelihoods and
reconstruction where the reference exposes the same root/conditioning
conventions. [Clavel et al. (2015)](#references) Recovery studies must vary
trait count relative to tips, diffusion correlations and weak attraction;
report covariance error, ancestral marginal coverage and joint ellipsoid
coverage where available. One trait can inform another through cross-trait
covariance, but extra dimensions also consume information.

The fourth milestone is complete for these model structures. Its implementation
checkpoint is `21ec5c3`, with 72 matched mvMORPH references and independent full
covariance, optimized-likelihood and conditioning checks. A full integration
run passed 2,240 tests with no failures. The executed dedicated page presents
the 448-dataset confirmation study and independent audit of all fitted
likelihoods and 21,280 ancestral node outputs. All fits converged, but joint
ancestral coverage is only about 68% for sixteen-trait BM and 85% for known-error
OU; unidentifiable star-tree rate estimates remain in the study. See the
[completed validation record](README.md#multivariate-confirmation-and-completed-milestone)
for scope, provenance, runtime and limitations.

## 5. Ordered threshold traits

### Implemented methods and completed confirmation study

```python
fit_discrete_threshold_mcmc(
    tree, data, nstates, *, state_labels=None, thresholds=None,
    root_state=None, priors=None, nchains=4, nsteps=10000,
    burnin=2000, thin=1, seed=None,
)

infer_ancestral_states_discrete_threshold(
    tree, data, nstates, *, state_labels=None, thresholds=None,
    root_state=None, priors=None, nchains=4, nsteps=10000,
    burnin=2000, thin=1, seed=None, model_fit=None, inplace=False,
)

simulate_discrete_threshold_trait(
    tree, thresholds, *, root_state=0.0, sigma2=1.0,
    state_labels=None, name="X", tips_only=False, inplace=False, seed=None,
)
```

Start with one ordered character and a **BM liability**. A latent numeric
value evolves continuously and the observed category is determined by its
position relative to ordered cutpoints. This is a different generative model
from a memoryless finite-state CTMC, not another rate constraint on Q.
It is appropriate when an ordered categorical trait has a defensible underlying
continuous interpretation. [Revell (2014)](#references)

`state_labels` explicitly gives order, which must not be inferred alphabetically.
There are `nstates-1` finite, strictly increasing thresholds. Category k is
selected by the half-open interval between adjacent thresholds, with the two
outer intervals unbounded; define equality consistently in simulation and
inference. Missing categories supply no interval constraint. Observed internal
categories constrain liabilities to intervals, not to arbitrary point values.

Location and scale are not both identifiable from categories alone. In the
fitter fix diffusion to one and the first threshold to zero; estimate positive
gaps for additional thresholds when `thresholds=None`. Binary inference thus
uses one fixed zero threshold. Supplied thresholds must already respect this
scale/location convention; reject incompatible values with an explanation.
With `root_state=None`, sample the root liability under an explicit proper
prior; a numeric root fixes it. This differs intentionally from ML Gaussian
root conditioning. The generative simulator can take arbitrary sigma2 and
thresholds; store them as truth and describe conversion into the inference
scale before parameter recovery comparisons.

`priors` specifies documented proper priors for the root and free threshold
gaps. Implemented defaults are `root ~ Normal(0, 2**2)` in standardized
liability units and independent `log(gap) ~ Normal(0, 1)` for each free
threshold gap. Return these values and version the defaults. Study prior
sensitivity, especially for rare categories; changing branch-time units with
diffusion fixed at one also requires transforming liability-scale priors for
an equivalent analysis. Validate all controls, record chain
seeds, adapt only during warmup, and preserve all post-warmup diagnostic
information. `nsteps` includes `burnin`; thinning defaults to one and is not a
substitute for checking mixing. Use several dispersed independent chains.

The fit result is a **posterior result**, with draws or a clearly documented
storage option, summaries, effective sample sizes, Monte Carlo errors,
rank-normalized split R-hat and sampler diagnostics. Failed mixing must remain
visible. Do not put a conditional latent Gaussian density in `log_likelihood`
and call it the exact observed-category likelihood. Do not feed this result
into ordinary AIC/AICc weights. A later comparison method would need a valid
marginal likelihood or a carefully defined phylogenetic predictive evaluation.

Reconstruction averages category indicators over liability/threshold draws,
returning `{name}_anc`, `{name}_anc_posterior`, liability means and credible
intervals. These probabilities integrate uncertainty in sampled parameters
under the specified priors, unlike the existing plug-in ML CTMC probabilities.
The simulator returns a stable DataFrame with `name` and
`f"{name}_liability"`, preserving both discrete observations and continuous
truth. It can call the BM continuous simulator before applying thresholds.
Do not extend this first stage to correlated liabilities or OU thresholds.

### Implementation and validation

Build simulation and likelihood checks before sampling. For two-tip binary
examples compare category probabilities with independent Gaussian orthant
integrals; for very small trees compare posterior summaries with numerical
integration. Test threshold order, the location/scale transformation,
missing/internal observations, zero branches and boundary equalities. Use
independent chains and quantify Monte Carlo error when checking agreement;
never make a tight deterministic test out of an unconverged MCMC estimate.

Compare matched **phytools `ancThresh`** posterior summaries after matching
liability scale, threshold treatment, root priors, observation constraints
and enough effective samples. Some proposed multi-category threshold priors
may lack a matching reference; label these comparisons unavailable until a
matched setup exists. Use simulation-based calibration and coverage studies,
including rare/absent states and weak information. This stage has a larger
validation burden than CTMC/Gaussian ML and should remain last in the sequence.

## Uncertainty work that is separate from character models

Parameter bootstrapping, Bayesian integration, model averaging and tree
uncertainty propagation deserve separate APIs and validation. They change
what uncertainty is represented rather than introducing a new evolutionary
process. Do not silently average fitted ancestral states in any method above.
A future ML model-averaging result must include within-model uncertainty and
between-model variation, match observations/root assumptions, record its
weights, and distinguish conditional weights from probabilities of a true
history. Hidden-rate models still have parameter uncertainty even though they
integrate over hidden states. Stochastic maps condition on a model too.

## Completion criteria for each implementation

1. Publish a focused design and parameter/root contract, implement shared
   primitives only as needed, and retain all existing PCM regression tests.
2. Provide a paired generator with explicit truth and deterministic RNG, plus
   independent analytic/enumerated numerical references. Do not validate a
   fitter solely against a simulator that shares its likelihood code.
3. Add a suite to `run_validation.py` with quick and confirmation modes,
   task-level multiprocessing, separate fit/score stages, and numerical-source
   provenance. Changes only to notebooks or this roadmap must not invalidate
   cached fits. Keep failures and weak-identifiability outcomes in denominators.
4. Store compact R fixtures with generation scripts and package versions.
   Claim numerical agreement only for matched quantities. Any accuracy or
   runtime advantage over R requires a paired, reproducible benchmark on the
   same data and conventions; none is established by this roadmap.
5. Create a didactic notebook and executed Markdown for each family: motivation,
   options and units, a plotted tree with observed traits **before fitting**, a
   main simulation-to-reconstruction demonstration, smaller contrasting cases,
   diagnostics, uncertainty, validation scope and cited references. Use Toyplot
   auto-rendering, readable tables and the curated annotation styles. Avoid
   extending the existing overview into an unwieldy all-method page.
6. Finish focused tests, relevant simulator regressions, inspected figures,
   documentation build and full-suite integration with no new failures, then a
   coherent commit. The [existing remote protocol](README.md#remote-execution-protocol)
   applies before substantial remote work: reviewable commit, explicit push,
   clean remote checkout, provenance, and return-sync of compact evidence.

Suggested commit-sized order: shared fixed-Q core → hidden simulation → hidden
fit/ASR → hidden fixtures/study/docs → regime BM → regime OU → correlated
simulation/fit/ASR → multivariate BM → multivariate OU → threshold simulation
and independent integrals → threshold sampling/ASR. Each family receives its
own evidence before proceeding. The first four families have completed their
validation milestones for the documented model structures and limitations.
Threshold confirmation evidence, final documentation interpretation, execution,
visual checks and documentation build are also complete. All five families meet
the stated v1 milestones within their recorded validation limitations; see the
[completion record](README.md#completed-character-model-roadmap).

## References

- Beaulieu, J. M., O’Meara, B. C., & Donoghue, M. J. (2013).
  [Identifying hidden rate changes in the evolution of a binary morphological character](https://doi.org/10.1093/sysbio/syt034).
  *Systematic Biology*, 62, 725–737. Origin of the hidden-rate model motivating
  the first stage.
- Boyko, J. D., & Beaulieu, J. M. (2021).
  [Generalized hidden Markov models for phylogenetic comparative datasets](https://doi.org/10.1111/2041-210X.13534).
  *Methods in Ecology and Evolution*, 12, 468–478. Generalized corHMM models and
  their implications for ancestral reconstruction.
- Beaulieu, J. M., Jhwueng, D.-C., Boettiger, C., & O’Meara, B. C. (2012).
  [Modeling stabilizing selection: expanding the Ornstein–Uhlenbeck model of adaptive evolution](https://doi.org/10.1111/j.1558-5646.2012.01619.x).
  *Evolution*, 66, 2369–2383. Regime-specific OU model structures and OUwie.
- Pagel, M. (1994).
  [Detecting correlated evolution on phylogenies: a general method for comparative analysis of discrete characters](https://doi.org/10.1098/rspb.1994.0006).
  *Proceedings of the Royal Society B*, 255, 37–45. Independent/dependent
  evolution of paired binary characters.
- Clavel, J., Escarguel, G., & Merceron, G. (2015).
  [mvMORPH: an R package for fitting multivariate evolutionary models to morphometric data](https://doi.org/10.1111/2041-210X.12420).
  *Methods in Ecology and Evolution*, 6, 1311–1319. Multivariate model fitting
  and candidate external references.
- Revell, L. J. (2014).
  [Ancestral character estimation under the threshold model from quantitative genetics](https://doi.org/10.1111/evo.12300).
  *Evolution*, 68. Liability-based ancestral inference and MCMC.
