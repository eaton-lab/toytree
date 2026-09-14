<div class="nb-md-page-hook" aria-hidden="true"></div>

# Ancestral state reconstruction

An ancestral reconstruction asks what unobserved states are plausible at internal nodes, given a tree, observations, and an evolutionary model. It is useful for investigating historical habitats, the presence of a structure, or changes in a quantitative trait. The inferred state is not an observation, and a single best state can conceal considerable uncertainty.

The methods below cover **discrete and continuous characters under several distinct evolutionary models**. Choose a tutorial from the character type and the historical question. Each page shows observations on a tree before inference, interprets reconstructed uncertainty, and explains the method's options and validation evidence.

## Choose a reconstruction method

| Question and observations | Model | Tutorial and method |
| --- | --- | --- |
| Which category might an ancestor have occupied? One categorical character; missing values and known internal states are allowed. | ER, SYM, or ARD CTMC | [Discrete ancestral states](pcm-asr-discrete-ctmc.md): `infer_ancestral_states_discrete_ctmc` |
| What numeric trait values are plausible? One complete continuous tip trait. | BM, OU, or EB | [Continuous ancestral states](pcm-asr-continuous.md): `infer_ancestral_states_continuous_ml` |
| What response is plausible given predictors and shared ancestry? A Gaussian response and a formula. | PGLS | [Regression-conditioned responses](pcm-asr-pgls.md): `infer_node_states_pgls` |
| How do supplied branch regimes affect continuous ancestors? A complete trait and historical regime map. | Regime-specific BM or OU | [Supplied continuous regimes](pcm-asr-continuous-regime.md): `infer_ancestral_states_continuous_regime_ml` |
| Which ancestral trait combinations are plausible? Several complete continuous traits. | Multivariate BM, scalar OU, or diagonal OU | [Multivariate ancestors](pcm-asr-multivariate-continuous.md): `infer_ancestral_states_multivariate_continuous_ml` |
| How uncertain are the character and an unobserved rate class? One categorical character. | Hidden-rate CTMC | [Hidden states](pcm-asr-discrete-hidden.md): `infer_ancestral_states_discrete_hidden_ctmc` |
| Which combinations of two binary characters are plausible? Either component can be missing. | Independent or dependent joint CTMC | [Correlated binary ancestors](pcm-asr-discrete-correlated.md): `infer_ancestral_states_discrete_correlated_ctmc` |
| Could ordered categories arise from an unobserved continuous propensity? One binary or ordered character. | Brownian threshold liability | [Categories and liabilities](pcm-asr-discrete-threshold.md): `infer_ancestral_states_discrete_threshold` |

Hidden-rate models reconstruct statistical rate classes, whose biological meaning is not known simply because a class has high probability. Supplied-regime models instead condition on a branch history you provide. Threshold models introduce a continuous liability rather than an unobserved CTMC rate class. These choices express different evolutionary hypotheses [Beaulieu et al. (2013); Revell (2014)](#references).

## Read uncertainty before interpreting history

Discrete reconstructions return probabilities for alternative categories. Continuous reconstructions return means and conditional variances; multivariate reconstruction also returns within-node covariance matrices. These quantities describe distributions, not a single verified historical state [Schluter et al. (1997)](#references).

Most ML reconstructions condition on estimated rates, covariance parameters, and root conventions. Their uncertainty does not integrate the uncertainty in those estimates. A Gaussian root conditioned at a fitted value has zero process variance, but that is not evidence that its parameter was estimated without uncertainty. Threshold posterior reconstruction instead averages over sampled liabilities, root values, and free cuts under specified priors. All these methods condition on the supplied tree and model assumptions.

Root treatment, measurement-error support, and missing-data handling vary among methods. PGLS additionally requires attention to predictor information at internal nodes. The individual tutorials make these conventions explicit rather than assuming that every method accepts the same observations.

## Node states and branch histories

A probability distribution at each node does not specify when, how often, or in which order a character changed along a branch. [Stochastic mapping](pcm-stochastic-mapping.md), through `simulate_stochastic_map`, samples complete discrete histories conditional on observed states and a rate model. Use it for questions about transition timing, event counts, or time spent in a state.

## Validation

The reconstruction framework is checked against independent Gaussian conditioning and exhaustive CTMC state enumeration. Specialized methods add matched R reference calculations, numerical integration, and empirical reconstruction studies. Each tutorial describes the evidence for its own outputs and links to the [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference). Numerical agreement and statistical calibration answer different questions; neither alone establishes that a more flexible model reconstructs history more accurately.

## References

- Schluter, D., Price, T., Mooers, A. Ø., & Ludwig, D. (1997). [Likelihood of ancestor states in adaptive radiation](https://pubmed.ncbi.nlm.nih.gov/28565128/). *Evolution*, 51, 1699–1711. Likelihood-based ancestral inference and uncertainty.
- Beaulieu, J. M., O’Meara, B. C., & Donoghue, M. J. (2013). [Identifying hidden rate changes in the evolution of a binary morphological character](https://doi.org/10.1093/sysbio/syt034). *Systematic Biology*, 62, 725–737. Hidden-rate models.
- Revell, L. J. (2014). [Ancestral character estimation under the threshold model from quantitative genetics](https://doi.org/10.1111/evo.12300). *Evolution*, 68, 743–759. Threshold reconstruction.
