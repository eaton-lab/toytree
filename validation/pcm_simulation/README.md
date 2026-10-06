# PCM trait-simulation hardening and validation

This directory defines the implementation and release-validation contract for
trait simulation in `toytree.pcm`. It is developer-facing and intentionally is
not included in the documentation navigation.

## Goals

The simulation API should serve two related purposes:

1. provide useful, statistically well-defined trait simulators for users; and
2. generate known-truth data for validating comparative methods in
   `pcm.phylolinalg` and `pcm.traits`.

Every public simulator must therefore document its probability model, parameter
units, root condition, tree requirements, random-number behavior, returned data
shape, and directly compatible fitting methods. Tests of output shape and seeded
values are necessary but are not sufficient: each distribution must also be
checked against an independently calculated expectation.

## Public API and compatibility policy

The recognizable method names and single-realization return types are retained:

| Method | Default return | Primary downstream methods |
| --- | --- | --- |
| `simulate_continuous_trait` | node-indexed `Series` | `fit_continuous_ml`, PIC, Blomberg's K |
| `simulate_multivariate_continuous_trait` | node-indexed `DataFrame` | joint BM/OU fitting and reconstruction, evolutionary covariance |
| `simulate_discrete_trait` | node-indexed `Series` | `fit_discrete_ctmc`, discrete ASR |
| `simulate_discrete_hidden_trait` | observed/hidden node-indexed `DataFrame` | hidden-rate fitting and reconstruction |
| `simulate_discrete_correlated_trait` | paired-character node-indexed `DataFrame` | dependent/independent character fitting |
| `simulate_discrete_threshold_trait` | category/liability node-indexed `DataFrame` | ordered threshold fitting and reconstruction |
| `simulate_pgls_trait` | tip-name-indexed `Series` | `pgls`, `pgls_matrix` |
| `simulate_pglm_trait` | tip-name-indexed `Series` or latent `DataFrame` | `pglm` |
| `simulate_stochastic_map` | `PCMStochasticMapResult` | conditional CTMC history summaries |

The existing methods continue to simulate one realization per call. Replicate
studies use independent `SeedSequence` children rather than changing a method's
return type according to an `nreplicates` argument. Inputs accept an integer,
`numpy.random.Generator`, `numpy.random.SeedSequence`, or `None`; Booleans and
negative integer seeds are rejected.

Zero-length branches are valid and produce deterministic transitions. Negative
or nonfinite branch lengths are invalid. A zero diffusion or residual variance
is a valid deterministic boundary. Multivariate diffusion matrices may be
positive semidefinite, including singular matrices, but must not be indefinite.

When `tips_only=True`, continuous and discrete simulators return rows in ToyTree
tip-index order. With `inplace=True`, those tip values are stored and internal
nodes receive missing values. All-node output remains indexed by numeric node
index. These conventions preserve current callers and are accepted by the named
inference methods.

## Continuous models

### Brownian motion

For an edge of duration `t`,

```text
X_child | X_parent ~ Normal(X_parent, sigma2 * t).
```

For multiple traits, `sigma2` is replaced by a diffusion matrix `R`. Conditional
on a fixed root state, tip covariance is the root-to-MRCA shared-time matrix
Kronecker-multiplied by `R`.

### Ornstein-Uhlenbeck

For one trait with optimum `theta`,

```text
E[X_child | X_parent] = theta + exp(-alpha*t) * (X_parent - theta)
Var[X_child | X_parent] = sigma2 * (1 - exp(-2*alpha*t)) / (2*alpha).
```

The `alpha=0` limit is Brownian motion. The public `optimum=None` default means
`theta=root_state`, preserving the current conditional-root model and matching
`fit_continuous_ml`. An explicit optimum supports a more general conditioned OU
simulation. Regime-specific optima are child-edge keyed like other regime
parameters.

For multiple traits, the transition is `exp(-A*t)` and covariance is the finite
time integral of `exp(-A*s) R exp(-A.T*s)`. The selection matrix must have
eigenvalues with nonnegative real components; zero components retain BM limits.

### Early burst

The instantaneous diffusion rate is `sigma2 * exp(r*t)` from the root, giving
branch variance

```text
sigma2 * (exp(r*t_child) - exp(r*t_parent)) / r,
```

with the exact Brownian limit at `r=0`. Multivariate EB uses the corresponding
pairwise integrated covariance implied by `R` and the per-trait `r` vector.

### Continuous validation gates

- empirical branch means and variances agree with analytic BM, OU, and EB
  transitions within Monte Carlo confidence bounds;
- empirical tip covariance agrees with the tree covariance kernel;
- multivariate BM/OU/EB covariance agrees with independent matrix calculations;
- zero branch lengths and zero/singular diffusion terms are exact;
- invalid branches and indefinite covariance matrices are rejected;
- seeded calls and spawned streams are reproducible;
- BM/OU/EB parameters are recoverable by `fit_continuous_ml` over replicated
  datasets without material bias under identifiable designs;
- BM simulations yield standardized PIC behavior and Blomberg's K near its BM
  expectation over replicates.

Regime-specific models are validated as simulation models. They are not claimed
to be recoverable by the current single-regime `fit_continuous_ml` implementation.

### Independent scalar continuous-distribution evidence

`run_continuous_analytic.py` validates the public `simulate_continuous_trait`
path against an independently constructed joint Gaussian law. It does not use
production simulation transitions, fitted covariance kernels, or ancestral
reconstruction routines as its reference.

Each edge has an affine transition `X_child = a*X_parent + b + noise`. BM has
`a=1, b=0, v=sigma2*t`. For OU, `a=exp(-alpha*t)` and
`b=optimum*(1-a)`; its innovation variance independently integrates
`sigma2*exp(-2*alpha*s)` over `s=0..t`. EB instead integrates
`sigma2*exp(r*s)` over the branch's absolute start and end times measured from
the root. Quadrature evaluates these defining integrals independently of the
closed-form expressions used by the production simulator.

A loading matrix propagates the independent branch innovations to every node,
giving the expected mean and full node covariance, including joint tip
covariance. Tests cross-check this construction against separate closed-form
shared-path covariance formulas for BM, OU, and EB, infinitesimal branch laws,
and explicitly calculated regime transitions.

The ten scenarios cover balanced, asymmetric, non-ultrametric, and multifurcating
trees, zero/short/long branches, a shifted OU optimum, strong OU attraction,
decelerating and accelerating EB, and branch-specific BM/OU/EB parameters.
Regime labels are supplied in reversed node-name order to check identity-based
alignment. Mixed regimes also include deterministic edges and exact BM limits.

`results-continuous-analytic.json` records 20,000 complete public simulations per
scenario (200,000 total). All 633 statistical and 33 deterministic checks passed:

- Node means have known Gaussian sampling distributions. Second moments about
  the known means have chi-square distributions. Node sums and differences
  additionally test cross-covariance, including shared ancestry among tips.
- Standardized branch innovations are checked for their normal quantiles,
  pairwise sign probabilities, and joint chi-square radius. This adds shape
  checks to the first and second moments.
- Exact Gaussian, chi-square, and binomial bounds are Bonferroni-corrected over
  every statistical check and scenario. Under the stated model, the combined
  Monte Carlo false-failure probability is bounded by `1e-6`; overlapping checks
  need not be independent. Tolerances are fixed before observing the samples.
- Fixed roots and zero-length branches have exact equality checks. Other
  deterministic affine transitions allow only the declared floating-point
  tolerance. These checks do not consume Monte Carlo error allowances.
- Negative controls demonstrate detection of wrong means, wrong variances, and
  shuffled node draws that preserve marginals but destroy shared ancestry.

The compact evidence retains expected and observed moments, every check's
threshold and outcome, seeds, model/tree settings, runtime, software versions,
and hashes of the reference and production source. It does not store the bulky
simulation arrays. Regression tests repeat the distribution checks with 3,000
simulations per scenario and also verify reciprocal branch/rate unit conversion.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python validation/pcm_simulation/run_continuous_analytic.py
python -m pytest tests/pcm/test_sim_continuous.py tests/pcm/test_sim_continuous_analytic.py
```

These checks complete the independent generative-distribution validation
milestone for the current scalar BM/OU/EB simulator and its documented regime
paths. Parameter recovery is complementary evidence, not the reference for
generator correctness. Finite testing is not a proof for every numerical input,
and this scalar milestone does not make claims about new model families.

## Discrete CTMC models

Off-diagonal Q entries are direct transition rates:

```text
q_ij = rate_scalar * relative_rates[i, j]
q_ii = -sum(j != i, q_ij)
P(t) = expm(Q*t).
```

ER shares one off-diagonal rate, SYM shares rates between each state pair, and
ARD permits each direction to differ. The stationary distribution is derived
from Q. `root_prior=None` uses that distribution when it is unique. For a
reducible ER or SYM model, the canonical uniform stationary prior is used; a
reducible ARD model requires an explicit prior because Q does not select a
unique default. A supplied root prior changes root sampling but does not change
Q.

State labels must be unique, nonmissing, hashable, and either all strings or all
non-Boolean integers. Their entered order defines Q row/column order and must be
carried into fitting so custom labels cannot silently reorder an ARD model.

### Discrete validation gates

- empirical single-edge transition frequencies agree with `expm(Q*t)`;
- empirical root frequencies agree with the resolved root prior;
- long-time frequencies approach the stationary distribution for irreducible Q;
- reducible ARD matrices require an explicit root prior, while zero-rate ER/SYM
  matrices use or override their canonical uniform prior correctly;
- ER, SYM, and ARD constraints and parameter counts are exact;
- custom state-label order survives simulation and fitting;
- fitted ER/SYM/ARD rates recover generating rates over replicated,
  sufficiently informative trees;
- no user validation depends on Python `assert` statements.

### Independent complete-tree distribution evidence

`run_discrete_analytic.py` validates the public `simulate_discrete_trait` call
against analytic targets that do not use any simulator or fitter probability
kernel, a numerical matrix exponential, or a stochastic-mapping implementation.
It enumerates every possible assignment of states to every node on a small tree:

```text
Pr(all node states) = root_prior[root] * product_edges P(parent, child; length).
```

The branch probabilities have independent closed forms:

- Three-state ER uses `P(t) = exp(-3*r*t)*I + (1-exp(-3*r*t))*J/3`.
- Three-state SYM uses the analytic eigenvectors of the symmetric chain
  `A <-> B <-> C`, with eigenvalues `0`, `-r`, and `-3*r`.
- Directional two-state ARD uses the two-state Kolmogorov solution, with
  stationary probabilities proportional to the incoming rates.
- Irreversible three-state ARD uses the integrated exponential waiting-time
  formula for `A -> B -> C`, including the absorbing final state and exact
  impossibility of reversals.

Five scenarios cover asymmetric non-ultrametric trees and a four-way polytomy,
nonuniform root priors, nonalphabetical state labels, zero and short branches,
and a long ER branch whose endpoint probabilities approach stationarity.
Full-joint probabilities check propagation through internal nodes and the joint
dependence induced by shared ancestry, including independent descendant draws
conditional on their parent. Node and node-pair marginals provide additional
power against errors that might be spread across many rare configurations.

The confirmation record `results-discrete-analytic.json` contains 20,000 complete
public simulations per scenario (100,000 total). Gates use exact binomial
quantiles for each frequency, with a Bonferroni correction over every checked
cell in all five scenarios. Under the specified model, the probability of any
Monte Carlo gate failing is bounded above by `1e-6`; no independence between
checks is assumed. This makes the tolerances depend on each target probability
and the replicate count, rather than an arbitrary common absolute error.
Zero-probability node-state configurations have an exact zero-observation
requirement.

The compact record includes configurations, seeds, root counts, per-check
errors and gate results, software versions, and hashes of the validation and
simulator source. The corresponding regression tests use 4,000 simulations per
scenario and additionally check the analytic laws' identity, composition, and rate derivative,
branch-unit conversion, and the exact zero-rate limit for ER, SYM, and ARD.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python validation/pcm_simulation/run_discrete_analytic.py
python -m pytest tests/pcm/test_sim_discrete.py tests/pcm/test_sim_discrete_analytic.py
```

These checks complete the independent generative-distribution validation
milestone for the current finite-state ER/SYM/ARD simulation framework. They
complement parameter recovery below; they do not equate finite testing with a
proof for every possible numeric input or validate a distinct future model.

## PGLS response simulation

The generative model is

```text
Y = X beta + epsilon,
epsilon ~ MVN(0, sigma2 * V_lambda).
```

As in `pgls` and `pgls_matrix`, the working tree is scaled to root height 1
before applying Pagel's lambda. Consequently, `sigma2` is residual variance on
the normalized-tree covariance scale, not on the input tree's original time
scale. Predictor rows are built by Patsy and output is indexed by retained tip
names after missing-row removal.

Validation covers the analytic residual covariance, exact `sigma2=0` behavior,
Patsy column alignment, numeric and categorical predictors, row filtering, and
replicated recovery of beta, lambda, and sigma2.

## PGLM response simulation

The simulator uses a latent phylogenetic process,

```text
eta = X beta + epsilon,
epsilon ~ MVN(0, sigma2 * V_lambda),
mu = inverse_link(eta),
Y | mu ~ selected response family.
```

Supported paths are binomial-logit, Poisson-log, negative-binomial-log,
Gamma-log/inverse, and beta-logit. Family dispersion parameters use the same
definitions as `_glm_families.py`.

The simulator is an exact generator for this stated latent model. The current
`pglm` fitter is a pruning-based IRLS approximation rather than the exact
integrated likelihood of that latent phylogenetic GLMM. Validation must therefore
report empirical bias, convergence, and coverage instead of claiming algebraic
estimator parity. Large systematic recovery failures belong to the later
inference-hardening phase rather than being hidden by changes to the generator.

## Stochastic mapping

Stochastic mapping is conditional posterior simulation rather than a generative
trait simulator. It remains in `pcm.sim` but is documented separately. It must:

- consume observed scalar tip states and a fitted CTMC result;
- sample the root posterior and descendant states jointly from parent to child;
- simulate conditioned histories from parent endpoints to child endpoints;
- retain uniformization as the default engine and rejection as an alternative;
- use strict positive-integer validation for replicate and attempt counts; and
- produce reproducible segment, event, dwell, transition, and node-state tables.

## Implementation milestones

1. Shared validation/RNG/output/regime/formula infrastructure and dead-code
   removal.
2. Continuous scalar and multivariate correctness plus analytic tests.
3. Discrete CTMC correctness, explicit state ordering, and recovery tests.
4. PGLS/PGLM consolidation and recovery validation.
5. Stochastic-mapping input consistency.
6. Fixed-seed quick and confirmation validation scripts with recorded evidence.
7. Source-notebook repair, paired-page regeneration, focused and broad tests.

## Replicated recovery study

`run_validation.py` provides two deterministic, task-parallel study modes:

```bash
python validation/pcm_simulation/run_validation.py --mode quick --ncores 4
python validation/pcm_simulation/run_validation.py --mode confirmation --ncores 8
```

The quick mode uses 16 independent 64-tip trees. The confirmation mode uses
100 independent 128-tip trees. Each replicate simulates and refits BM, OU, EB,
ER, ARD, PGLS, and binomial PGLM data; it also checks standardized PICs and
Blomberg's K. Seeds are spawned deterministically from the recorded base seed,
and each replicate is an independent process task.

The checked-in `results-confirmation.json` passed every predeclared release
gate. Across 100 datasets, all BM/OU/EB and PGLS fits converged. Median ratios
of estimated to generating diffusion variance were 1.002 for BM, 1.173 for OU,
and 0.786 for EB; median OU-alpha and EB-r errors were 0.184 and 0.157. BM
standardized PIC variance was 1.009 times its expectation and median Blomberg's
K was 0.944. PGLS recovered its coefficients without material average bias,
with median variance ratio 0.998 and median lambda error -0.002. ER and ARD
preserved the entered state order and their median rate ratios were close to
one.

The complete distributions are important. A single discrete character can
provide very little information about a CTMC rate, so ER/ARD rate estimates
have a long upper tail despite good median recovery. OU alpha and diffusion
likewise show a correlated upper tail on individual datasets. These are
single-dataset inference-identifiability limitations, not failures of the
independently validated transition simulators. PGLM is reported separately as
diagnostic-only: its exact latent generator exposed modest attenuation in the
current approximate fitter (mean binomial intercept and slope errors 0.091 and
-0.092), which belongs to inference hardening rather than simulator repair.

The evidence files are intentionally compact: `results-quick.json` is the
development check and `results-confirmation.json` is the release record. They
store every per-replicate estimate, environment versions, configuration,
seeds, summaries, and gate outcomes without caches or large intermediate data.

Each milestone is committed and pushed only after its focused tests pass. Public
API breaks outside the compatibility rules above require explicit review. The
developer README itself must remain absent from `mkdocs.yml`.

## Completion criteria

This effort is complete when:

- all public simulator docstrings fully specify every parameter and model unit;
- analytic and fixed-seed distributional gates pass;
- named inference methods accept simulator outputs without manual relabeling;
- replicated recovery results and known limitations are recorded;
- focused PCM tests and relevant documentation checks pass;
- the full applicable suite has no new failures; and
- the branch contains coherent commits with no unexplained tracked changes.

## Expanded independent generator audit

The simulation documentation milestone adds dedicated analytic suites for
multivariate continuous, PGLS, PGLM, threshold, hidden-state, and correlated
binary generators. These studies call each public simulator repeatedly and
compare its output with an independent probability model. They complement the
scalar continuous and homogeneous CTMC evidence above and the earlier
simulator-to-fitter recovery study; parameter recovery is not an oracle for a
generator's probability distribution.

| Suite | Independent target | Documentation |
| --- | --- | --- |
| `multivariate` | Joint Gaussian laws from shared branches, integrated OU matrix differential equations, and EB diffusion integrals | `pcm-simulate-multivariate` |
| `pgls` | Explicit formula expectations and covariance from shared root paths, with the documented root normalization and Pagel transformation | `pcm-simulate-pgls` |
| `pglm` | Independent latent Gaussian covariance, conditional response CDFs, and quadrature-integrated response probabilities | `pcm-simulate-pglm` |
| `threshold` | Shared-path Gaussian liabilities and univariate/bivariate Gaussian category interval probabilities | `pcm-simulate-discrete-threshold` |
| `hidden` | Hand-constructed compound generators, independently evaluated uniformization series, and complete small-tree state enumeration | `pcm-simulate-discrete-hidden` |
| `correlated` | Hand-constructed component transition rates, independent uniformization, and joint/component state enumeration | `pcm-simulate-discrete-correlated` |

### Confirmation results

All six suites passed after 20,000 public simulations per scenario: **900,000
realizations across 45 scenarios**. The final score-only run reused saved draws
for every task, including cases rescored after independent reference review.

| Suite | Scenarios | Public realizations | Statistical/probability checks | Additional deterministic checks |
| --- | ---: | ---: | ---: | ---: |
| Multivariate | 10 | 200,000 | 1,922 | 59 |
| PGLS | 7 | 140,000 | 436 | 26 |
| PGLM | 8 | 160,000 | 518 | 27 |
| Threshold | 6 | 120,000 | 1,371 | 52 |
| Hidden-state | 8 | 160,000 | 8,278 | Included in exact-zero probability checks |
| Correlated | 6 | 120,000 | 6,608 | Included in exact-zero probability checks |

Independent peer review cross-checked the matrix differential equations,
compound generators, state enumeration, singular Gaussian cases, and numerical
probability bounds. It strengthened near-perfect Gaussian interval integration
and separated ordinary affine arithmetic tolerances from singular SVD sampling
tolerances. Regression simulation also received a demonstrated correctness fix:
zero-length branches previously gained a small artificial variance through an
implicit epsilon; PGLS and PGLM now preserve the simulator's exact zero edges.

### Running and scoring studies

Use the repository's development environment, and limit BLAS threads when
running independent tasks concurrently. Quick mode uses 3,000 public simulation
calls per case; confirmation uses 20,000. The suite's cases and probability
bounds are declared before sampling. Each suite allocates a combined Monte
Carlo false-failure probability no greater than `1e-6` across its statistical
checks. Numerical integration allowances are recorded separately. Negative
controls verify sensitivity to wrong means, variances, rates, category decoding,
or dependence while preserving other aspects of the distribution.

```bash
# A quick audit of one method.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python \
    validation/pcm_simulation/run_simulation_analytic.py \
    --suite threshold --mode quick --workers 3

# Generate the confirmation draws for all six methods.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python \
    validation/pcm_simulation/run_simulation_analytic.py \
    --suite all --mode confirmation --stage simulate --workers 3

# Score the saved draws without calling the simulators again.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python \
    validation/pcm_simulation/run_simulation_analytic.py \
    --suite all --mode confirmation --stage score --workers 3
```

The default `--stage all` combines sampling and scoring and reuses valid saved
samples. Task seeds depend on suite/case identity and the base seed, so changing
worker count, task completion order, or suite selection does not change a
realization. A score-only run raises if the required cache is missing; it never
silently samples replacement data. Individual arrays are kept in ignored
`cache-v*/` directories. Compact `results-<suite>-analytic.json` files retain
settings, source/environment provenance, bounds, outcomes, and runtime.

The cache distinguishes the code that generates samples from the code that
scores them. Changes to the generator, its dependencies, settings, or recorded
software environment invalidate sampling keys. Formatting, comments, docstrings,
and documentation edits do not. Independent scoring changes can reuse saved
arrays while recording the revised reference source. Source hashes are retained
alongside semantic sampling fingerprints so provenance remains inspectable.

### Interpreting the evidence

The Gaussian suites test means, covariance-sensitive projections, and
standardized innovation distributions. Discrete suites test joint node states
as well as marginal and component probabilities. Threshold checks additionally
verify every category assignment against its saved liability. The PGLM suite
checks both latent variation and conditional observation sampling, including
independence of observation noise across tips. Its approximate IRLS fitter is
not used as a reference for the latent generator.

Fixed roots and zero-duration transitions receive exact checks where the model
implies exact copying. Other deterministic affine relations allow declared
floating-point error. Singular multivariate sampling separately records the
null-direction tolerance required by NumPy's numerical matrix factorization.
These numerical checks are distinct from sampling confidence bounds.

### Documentation and release workflow

Each canonical simulation notebook contains a short first call, model and
parameter teaching, trait drawings before inference, a main demonstration,
smaller examples, analysis links, a completed-evidence validation section, and
references. Save executed outputs in `docs/src`, then publish the paired
Markdown using `docs/nb_to_md.py --no-execute`. Review the actual Zensical site at
desktop and narrow widths. Keep stochastic mapping's existing name: it samples
histories conditional on observations and is linked separately from the eight
generative trait simulators.

Run focused simulation tests for each milestone, the relevant downstream
regressions after production changes, and a full-suite comparison to the saved
baseline at integration. The baseline for this expansion was 2,650 passed,
6 skipped, and one existing failure in the network major-tree parser
(`test_single_admixture_edge`); network behavior is outside this milestone.

Confirmation runs are local by default. Before any substantial remote run,
review and commit the intended changes, explicitly authorize a push, and record
the exact commit to run. On a clean remote checkout, fetch that branch and check
out the recorded commit before executing the commands above in the matching
environment. Return the result JSON files, logs, and any desired caches with
source/environment provenance; verify their commit and fingerprints locally
before committing compact evidence. Do not merge unrelated remote edits or
publish documentation as part of a statistical run.

### OU threshold simulation

`simulate_discrete_threshold_trait(model="OU", ...)` supports homogeneous or
supplied-regime optima, with shared attraction and diffusion. The independent
[full-path study](run_threshold_ou_analytic.py) generated **160,000 datasets**;
all **505 prespecified distributional checks passed**. Gaussian innovations and
category interval probabilities are calculated independently of the production
simulator and fitting helpers. The cases include weak/strong attraction, the BM
limit, unequal ages, polytomies, zero edges and diffusion, branch-unit changes,
and regimes. The [compact report](results-threshold-ou-analytic.json) retains
every comparison and its family-wise error allowance. The
[threshold simulation notebook](../../docs/src/pcm-simulate-discrete-threshold.ipynb)
shows the new examples; [OU inference validation](../pcm_inference/README-threshold-ou.md)
is recorded separately.
