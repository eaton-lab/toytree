<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic comparative methods

Phylogenetic comparative methods (PCM) use a tree and species observations to study trait variation and evolution. Relatives share history, so their measurements can carry overlapping information. A phylogeny helps us account for that dependence when estimating evolutionary change, testing associations, or investigating ancestors [Felsenstein (1985); Pagel (1999)](#references).

Choose a starting point from the question you want to answer. Each tutorial explains the assumptions, supported estimators, and diagnostic checks for its method.

<a id="choose-an-inference-method"></a>
## Choose a comparative method

| I want to… | Start here |
| --- | --- |
| Describe resemblance or repeated trait patterns | [Explore trait patterns](#explore-trait-patterns) |
| Estimate how a character evolves along branches | [Continuous](#continuous-trait-evolution) or [discrete trait evolution](#discrete-trait-evolution) |
| Test a predictor relationship or compare groups | [Regression and group comparisons](#regression-and-group-comparisons) |
| Investigate ancestors or possible gains and losses | [Ancestral states and histories](#ancestral-states-and-histories) |
| Generate observations to understand or evaluate a method | [Simulation](#simulation) |

## Distinguish the questions before choosing a model

**Pattern and process.** Phylogenetic signal describes resemblance among relatives. It does not identify the process responsible for that resemblance. Parsimony indices summarize minimum-change fit to a topology; estimating transition rates requires a model of change along branches.

**Joint evolution and regression.** A multivariate evolutionary model estimates covariance among trait changes. Regression estimates a response relationship conditional on supplied predictors. A categorical predictor can be used in Gaussian regression; it is the response distribution that motivates choosing a Gaussian or non-Gaussian response model.

**Known and hidden regimes.** A supplied-regime model uses branch assignments you provide. A hidden-rate model treats its rate classes as unobserved. Neither an assigned environment nor an inferred statistical class establishes a biological mechanism on its own.

**Transitions and thresholds.** A discrete CTMC models transitions among categories directly. A threshold model generates ordered categories from a continuous liability. Both can describe binary observations, but they make different assumptions about the underlying evolution.

**States and histories.** An ancestral state distribution describes a node. A stochastic map includes changes within branches. Matching states at two endpoints do not rule out intervening changes and reversals.

<a id="trait-patterns-and-covariance"></a>
## Explore trait patterns

Use these tools to describe observations or understand the dependence implied by a tree, then choose a process or regression model for a more specific hypothesis.

- [Phylogenetic signal](phylogenetic_signal.md): quantify resemblance among relatives with Blomberg's K or Pagel's lambda.
- [Independent contrasts](pcm-pic.md): examine standardized continuous-trait differences under BM assumptions.
- [Homoplasy and parsimony indices](pcm-parsimony-CI-RI.md): summarize the minimum changes needed to explain discrete observations on a topology.
- [Phylogenetic covariance](pcm-covariance.md): connect shared branch paths to covariance among species.

<a id="continuous-trait-models"></a>
## Continuous trait evolution

A numeric trait may evolve through diffusion, attraction toward an optimum, or changes in its variance rate. Choose the model according to the evolutionary comparison and the observations available.

| Question | Tutorial |
| --- | --- |
| Is a single trait consistent with diffusion, attraction, or a temporal rate trend? | [Fit BM, OU, and EB](pcm-fit-continuous.md) |
| Do supplied environments or clades differ in rates or optima? | [Continuous traits under known regimes](pcm-fit-continuous-regime.md) |
| Do changes in several traits covary? | [Joint evolution of continuous traits](pcm-fit-multivariate-continuous.md) |

The tutorials distinguish supported fitting models from broader processes available for simulation. Known measurement error, root assumptions, and parameter boundaries also affect which comparisons are appropriate.

<a id="discrete-trait-models"></a>
## Discrete trait evolution

| Question | Tutorial |
| --- | --- |
| Do rates differ among state pairs or directions of change? | [Transition rates: ER, SYM, and ARD](pcm-fit-discrete.md) |
| Could unobserved rate variation explain a character's pattern? | [Hidden-rate models](pcm-fit-discrete-hidden.md) |
| Does one binary character's state affect another's transition rates? | [Correlated binary characters](pcm-fit-discrete-correlated.md) |
| Could ordered categories reflect a continuous propensity? | [Threshold models](pcm-fit-discrete-threshold.md) |

The threshold sequence contains four complementary tutorials: [Brownian liability](pcm-fit-discrete-threshold.md), [OU liability with one optimum](pcm-fit-discrete-threshold-ou.md), [OU liability under known regimes](pcm-fit-discrete-threshold-regime.md), and [MCMC diagnostics and continuation](pcm-fit-discrete-threshold-optimization.md). The first three develop distinct evolutionary hypotheses; the fourth supports their Bayesian sampling workflows.

<a id="regression-and-anova"></a>
## Regression and group comparisons

Regression asks how a response varies with predictors after accounting for shared ancestry. Group comparisons can be expressed within the same framework. Select a response model first, then inspect the estimation and uncertainty assumptions in its tutorial.

- [Phylogenetic generalized least squares (PGLS)](pgls.md) estimates relationships for a numeric response with Gaussian residuals and numeric or categorical predictors.
- [Phylogenetic generalized linear models (PGLM)](pcm-pglm.md) address supported binary, count, and other response distributions. Review the approximate fitting procedure and calibration limitations.
- [Phylogenetic ANOVA](pcm-anova.md) tests whole formula terms and nested Gaussian models, including adjusted group differences and interactions.

A binary response can motivate regression when the question concerns predictor effects, or CTMC fitting when the question concerns gains and losses along branches. The observation type alone does not choose the analysis.

## Ancestral states and histories

The [reconstruction guide](pcm-ancestral-state-reconstruction.md) links the fitted evolutionary models to ancestral questions. Continuous reconstructions describe plausible values, discrete reconstructions describe category probabilities, and multivariate reconstructions describe uncertainty in trait combinations. PGLS predictions additionally depend on the predictor information available at ancestral nodes.

For events along branches, [analyze stochastic histories](pcm-stochastic-mapping.md). These histories are sampled conditional on observed states and fitted rates. Most ML reconstructions likewise condition on estimated parameters; threshold posterior reconstruction averages over its sampled parameters and liabilities. Their reported uncertainty does not automatically include uncertainty in the phylogeny or model choice.

<a id="simulate-data-with-a-known-origin"></a>
## Simulation

The [simulation guide](pcm-simulate-traits.md) helps choose a generator for an evolutionary question and connects it to visualization and analysis. Simulating known ancestors or latent values provides a reference against which to evaluate inference, while the analysis should receive only the observations available in the intended study.

[Design a simulation study](pcm-simulation-study.md) extends one example into independent replicates, with recovery summaries and fitting failures retained. Repeated datasets assess analysis performance. Repeated stochastic maps instead explore histories conditional on a particular dataset and fitted model.

## Shared conventions and supporting tools

Align observations by explicit tip or node identities. Missing-data rules vary: many continuous methods require complete tips, discrete models can integrate over missing observations, and regression uses formula-based row filtering. Follow the relevant method's input conventions before dropping data.

Branch lengths determine evolutionary-rate units. Regression uses its documented root-height normalization; parsimony indices use topology without branch lengths. Root assumptions and measurement-error support also vary among methods.

Use `aic_table` to compare compatible likelihood fits to the same observations, as demonstrated in the [continuous](pcm-fit-continuous.md) and [discrete](pcm-fit-discrete.md) fitting tutorials. Threshold posterior results are not ordinary AIC fits. The module also exposes tree-only summaries such as `get_equal_splits`, `get_tip_level_diversification`, and `get_relative_evolutionary_divergence`; these summarize tree structure rather than fit observed traits.

## Validation and interpretation

The [inference validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) distinguishes independent numerical checks, matched R comparisons, and empirical recovery studies. Each method page explains its own evidence and limitations. Inspect convergence, parameter boundaries, and sampling diagnostics before interpreting a fitted result biologically.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Shared ancestry, Brownian comparative models, and independent contrasts.
- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Models and statistical inference for comparative evolutionary questions.
