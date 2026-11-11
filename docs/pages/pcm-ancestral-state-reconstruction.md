<div class="nb-md-page-hook" aria-hidden="true"></div>

# Ancestral state reconstruction

An ancestral reconstruction asks what unobserved states are plausible at internal nodes, given a tree, observations, and an evolutionary model. It is useful for investigating historical habitats, the presence of a structure, or changes in a quantitative trait. The inferred state is not an observation, and a single best state can conceal considerable uncertainty.

The methods below follow the continuous, discrete, and regression model families in the [comparative-method guide](pcm.md). Choose a tutorial from the character type and the historical question. Each page shows observations on a tree before inference, interprets reconstructed uncertainty, and explains the method's options and validation evidence.

## Choose a reconstruction method

| Question and observations | Model | Tutorial and method |
| --- | --- | --- |
| What numeric trait values are plausible? One complete continuous tip trait. | BM, OU, or EB | [Continuous ancestral states](pcm-asr-continuous.md): `infer_ancestral_states_continuous_ml` |
| How do supplied branch regimes affect continuous ancestors? A complete trait and historical regime map. | Regime-specific BM or OU | [Supplied continuous regimes](pcm-asr-continuous-regime.md): `infer_ancestral_states_continuous_regime_ml` |
| Which ancestral trait combinations are plausible? Several complete continuous traits. | Multivariate BM, scalar OU, or diagonal OU | [Multivariate ancestors](pcm-asr-multivariate-continuous.md): `infer_ancestral_states_multivariate_continuous_ml` |
| Which clades have unanimous known tip labels? One categorical character. | Deterministic conjunctive rule | [Conjunctive labels](pcm-asr-conjunctive.md): `infer_ancestral_states_discrete_conjunctive` |
| Which category might an ancestor have occupied? One categorical character; missing values and known internal states are allowed. | ER, SYM, or ARD CTMC | [Discrete ancestral states](pcm-asr-discrete-ctmc.md): `infer_ancestral_states_discrete_ctmc` |
| How uncertain are the character and an unobserved rate class? One categorical character. | Hidden-rate CTMC | [Observed states and hidden regimes](pcm-asr-discrete-hidden.md): `infer_ancestral_states_discrete_hidden_ctmc` |
| Which combinations of two binary characters are plausible? Either component can be missing. | Independent or dependent joint CTMC | [Correlated binary ancestors](pcm-asr-discrete-correlated.md): `infer_ancestral_states_discrete_correlated_ctmc` |
| Could ordered categories arise from an unobserved continuous propensity? One binary or ordered character. | BM or OU threshold liability, including supplied optima regimes | [Categories and liabilities](pcm-asr-discrete-threshold.md): `infer_ancestral_states_discrete_threshold` |
| What response is plausible given predictors and shared ancestry? A Gaussian response and a formula. | PGLS | [Ancestral prediction with PGLS](pcm-asr-pgls.md): `infer_node_states_pgls` |

Hidden-rate models reconstruct statistical rate classes, whose biological meaning is not known simply because a class has high probability. Supplied-regime models instead condition on a branch history you provide. Threshold models introduce a continuous liability rather than an unobserved CTMC rate class. These choices express different evolutionary hypotheses [Beaulieu et al. (2013); Revell (2014)](#references).

Choose the evolutionary model from its [fitting tutorial](pcm.md#choose-a-comparative-method) before interpreting a reconstruction. The individual pages explain whether they take an existing fit or fit internally. To assess accuracy against known ancestors, begin with a [simulation](pcm-simulate-traits.md) and keep its internal values separate from the observations passed to inference.

## Read uncertainty before interpreting history

Model-based discrete reconstructions return probabilities for alternative categories. Conjunctive labeling instead reports only unanimous states, with no fitted model or probabilities. Continuous reconstructions return means and conditional variances; multivariate reconstruction also returns within-node covariance matrices. These quantities describe distributions, not a single verified historical state [Schluter et al. (1997)](#references).

Most ML reconstructions condition on estimated rates, covariance parameters, and root conventions. Their uncertainty does not integrate the uncertainty in those estimates. A Gaussian root conditioned at a fitted value has zero process variance, but that is not evidence that its parameter was estimated without uncertainty. Threshold posterior reconstruction instead averages over sampled liabilities, root values, and free cuts under specified priors. All these methods condition on the supplied tree and model assumptions.

Root treatment, measurement-error support, and missing-data handling vary among methods. PGLS additionally requires attention to predictor information at internal nodes. The individual tutorials make these conventions explicit rather than assuming that every method accepts the same observations.

## Node states and branch histories

A probability distribution at each node does not specify when, how often, or in which order a character changed along a branch. [Stochastic mapping](pcm-stochastic-mapping.md), through `simulate_stochastic_map`, samples complete discrete histories conditional on observed states and a rate model. Use it for questions about transition timing, event counts, or time spent in a state. The [mapping simulation tutorial](pcm-simulate-stochastic-map.md) explains how to generate and inspect these conditional histories, and the [overlay tutorial](anno-add-edge-stochastic-map.md) covers drawing them.

## Reconstruct from the command line

`toytree anc-state <method>` offers the methods above and `pic`, using features
already stored on the tree. Import a trait table first, then keep the annotated
tree for drawing and save the full scientific outputs in a result directory:

```bash
toytree load-data -i TREE.nwk --table traits.tsv \
  | toytree anc-state ctmc --feature habitat --nstates 3 \
      --results-dir results/ctmc --stats \
  | toytree draw --node-labels habitat_anc -o ancestors.svg
```

The tree retains reconstructed states and their scientific metadata. The
result directory additionally preserves fit summaries, labeled probabilities,
and method-specific quantities such as joint probabilities or covariance
matrices in TSV and typed JSON. Requested settings and effective fit settings
are recorded separately. `-p/--prefix` keeps multiple reconstructions on
the same tree; `--overwrite-features` explicitly replaces generated values and
their metadata. Threshold `--storage-path` separately retains raw draws and
checkpoints; summary files alone cannot resume sampling. Incomplete runs return
no reconstructed tree and retain their checkpoints. Completed runs can still
warn about mixing or probability precision; inspect both before interpreting
ancestral states.

Use `toytree anc-state --list --json` or a method's `--help`/`--schema` to
inspect the installed interface. The [CLI guide](cli-analysis.md#reconstruct-a-categorical-trait)
demonstrates input preparation, pipelines, and result files. Python remains appropriate
for more complex model constraints and reusing fitted model objects.

## Validation

The reconstruction framework is checked against independent Gaussian conditioning and exhaustive CTMC state enumeration. Specialized methods add matched R reference calculations, numerical integration, and empirical reconstruction studies. Each tutorial describes the evidence for its own outputs and links to the [validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference). Numerical agreement and statistical calibration answer different questions; neither alone establishes that a more flexible model reconstructs history more accurately.

## References

- Schluter, D., Price, T., Mooers, A. Ø., & Ludwig, D. (1997). [Likelihood of ancestor states in adaptive radiation](https://pubmed.ncbi.nlm.nih.gov/28565128/). *Evolution*, 51, 1699–1711. Likelihood-based ancestral inference and uncertainty.
- Beaulieu, J. M., O’Meara, B. C., & Donoghue, M. J. (2013). [Identifying hidden rate changes in the evolution of a binary morphological character](https://doi.org/10.1093/sysbio/syt034). *Systematic Biology*, 62, 725–737. Hidden-rate models.
- Revell, L. J. (2014). [Ancestral character estimation under the threshold model from quantitative genetics](https://doi.org/10.1111/evo.12300). *Evolution*, 68, 743–759. Threshold reconstruction.
