<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic comparative methods

Phylogenetic comparative methods (PCM) use a tree and species observations to study trait variation and evolution. Relatives share evolutionary history, so their observations may carry overlapping information. The phylogeny describes that dependence and connects present-day variation with models of historical change [Felsenstein (1985); Pagel (1999)](#references).

The `toytree.pcm` module includes **simulation, model fitting, comparative statistics, and ancestral reconstruction**. These can be used to describe a phylogenetic pattern, estimate an evolutionary process, test an association, or investigate ancestral states.

## Simulate data with a known origin

Trait simulation is an explicit *data-generating model* for an evolutionary hypothesis. It generates observations with known parameters, helping us understand a model, evaluate recovery, or investigate power. The [simulation overview](pcm-simulate-traits.md) provides a guide for continuous, discrete, multivariate, and regression simulators.

## Choose an inference method

Below is a brief description of the inference methods available in `pcm` and their intended applications.

### Continuous trait models

These methods ask how characters change along branches. Choose from the observations and evolutionary hypothesis; additional parameters need biological justification and enough information to estimate them.

| Evolutionary question | Observations | Start with |
| --- | --- | --- |
| Does a continuous character follow diffusion, attraction toward an optimum, or a temporal rate trend? | One numeric trait, such as log body size | [`fit_continuous_ml`](pcm-fit-continuous.md): BM, OU, and EB models |
| Do supplied environments or clades have different diffusion rates or optima? | A numeric trait and known incoming-branch regimes | [`fit_continuous_regime_ml`](pcm-fit-continuous-regime.md): supported BM/OU regime models |
| How do several continuous characters evolve together? | Multiple numeric traits measured on the same species | [`fit_multivariate_continuous_ml`](pcm-fit-multivariate-continuous.md): diffusion covariance and supported BM/OU models |

### Discrete trait models

| Evolutionary question | Observations | Start with |
| --- | --- | --- |
| What are the rates and directions of change among categories? | One categorical trait, such as habitat or presence/absence | [`fit_discrete_ctmc`](pcm-fit-discrete.md): ER, SYM, and ARD transition-rate models |
| Could unobserved rate variation explain a categorical character's evolution? | One categorical trait; rate regimes are unobserved | [`fit_discrete_hidden_ctmc`](pcm-fit-discrete-hidden.md): hidden-rate CTMC models |
| Does one character's transition rate depend on another character's state? | Two binary characters | [`fit_discrete_correlated_ctmc`](pcm-fit-discrete-correlated.md): independent versus dependent rates |
| Could ordered categories reflect an underlying continuous propensity? | One ordered categorical character | [`fit_discrete_threshold_mcmc`](pcm-fit-discrete-threshold.md): BM or [OU liability](pcm-fit-discrete-threshold-ou.md), including [supplied optima regimes](pcm-fit-discrete-threshold-regime.md) |

Hidden-rate models introduce unobserved rate regimes; threshold models introduce a continuous liability whose position determines the category. These are different hypotheses. Likewise, supplied-regime models use branch assignments provided by the user; they do not discover regime locations.

### Regression and ANOVA

Regression asks how a response varies **conditional on supplied predictors**. A categorical predictor can belong in a Gaussian PGLS or ANOVA model: the response distribution determines whether a non-Gaussian regression is needed. A binary response can motivate PGLM when testing predictor effects, or CTMC fitting when studying its evolutionary transition process.

| Evolutionary question | Observations | Start with |
| --- | --- | --- |
| Is a continuous response associated with predictors after accounting for shared ancestry? | A numeric response and numeric or categorical predictors | [`pgls`](pgls.md): Gaussian phylogenetic regression |
| Do groups differ, or does a whole formula term improve the model? | A numeric response, group labels, and optional covariates | [`pgls_anova`](pcm-anova.md): joint term tests and nested Gaussian-model comparisons |
| How does a binary, count, or other supported non-Gaussian response depend on predictors? | A response with an appropriate family/link and supplied predictors | [`pglm`](pcm-pglm.md): approximate phylogenetic GLM; review its estimator and calibration limitations |

### Trait patterns and covariance

| Evolutionary question | Observations | Start with |
| --- | --- | --- |
| How strongly do relatives resemble one another for this trait? | One numeric trait | [Blomberg's K and Pagel's lambda](phylogenetic_signal.md): `phylogenetic_signal_k` and `phylogenetic_signal_lambda` |
| What are the standardized evolutionary differences under BM? | Continuous tip traits | [`get_phylogenetic_independent_contrasts`](pcm-pic.md): contrasts for inspecting variation or relationships among changes |
| How well do discrete characters fit the topology under minimum-change scoring? | Discrete trait observations | [`consistency_and_retention_indices`](pcm-parsimony-CI-RI.md): CI, RI, and homoplasy summaries |

Phylogenetic signal describes resemblance without identifying the process that produced it. Parsimony indices describe minimum-change fit without estimating transition rates. These are useful descriptive statistics to examine alongside other models chosen to answer a rate, regression, or historical question.

## Ancestral states and histories

[Ancestral state reconstruction](pcm-ancestral-state-reconstruction.md) estimates plausible **states at nodes**. Discrete models return category probabilities; continuous models return state estimates and uncertainty. The reconstruction overview links to eight dedicated tutorials, grouped by model and character type. Regression-based ancestral predictions require attention to the predictors available at internal nodes.

[Stochastic mapping](pcm-stochastic-mapping.md), through `simulate_stochastic_map`, samples **histories along branches**, conditional on observed states and a rate model. A node's most probable state does not specify the timing or number of changes along its incoming branch. Examining stochastic histories can provide a more detailed view of evolutionary dynamics.

Many ML reconstructions condition on estimated model parameters. Threshold posterior reconstruction integrates over its sampled root, cuts, and liabilities. Neither automatically incorporates uncertainty in the tree or in every modeling assumption.

## Shared conventions and supporting tools

Match labeled observations to explicit tip or node identities. Missing-data rules vary: many continuous methods require complete tips, discrete models can integrate over missing observations, and regression uses formula-based row filtering. Check the method page before preparing or dropping observations.

Branch lengths determine evolutionary-rate units and must satisfy the chosen method's requirements. Regression uses its documented root-height normalization; parsimony indices use topology without branch lengths. Root assumptions and measurement-error support also vary among methods.

[Covariance helpers](pcm-covariance.md), including `get_vcv_matrix_from_tree` and `get_corr_matrix_from_tree`, describe the dependence implied by a tree. `aic_table` supports comparisons such as those in the [continuous](pcm-fit-continuous.md) and [discrete](pcm-fit-discrete.md) fitting pages. Compare compatible likelihoods for the same observations; a threshold posterior result is not an ordinary AIC fit.

The module also exposes tree-only summaries: `get_equal_splits`, `get_tip_level_diversification`, and `get_relative_evolutionary_divergence`. These summarize tree structure and branch lengths rather than fitting a model to observed traits.

## Validation and interpretation

The [inference validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) separates independent numerical checks, matched comparisons with R implementations, and empirical recovery studies. Numerical agreement alone establishes neither calibrated intervals nor a statistical advantage over R. Each method page explains its evidence and limitations, including weak parameter identification, optimizer boundaries, approximate objectives, or poor MCMC mixing. Inspect the returned diagnostics before interpreting a fitted model biologically.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15. Shared ancestry, Brownian comparative models, and independent contrasts.
- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884. Models and statistical inference for comparative evolutionary questions.
