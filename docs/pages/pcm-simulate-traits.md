<div class="nb-md-page-hook" aria-hidden="true"></div>

# Choose a simulation for your evolutionary question

Simulation lets us specify an evolutionary process, see what observations it produces, and ask how well an analysis can recover what generated them. Start with the question you want to explore. The tutorials below connect each model to a drawing and a suitable analysis.

## Choose an experiment

| Question | Simulation tutorial | Analyze the observations |
| --- | --- | --- |
| How do shared ancestry, attraction, or changing rates affect a quantitative trait? | [Continuous traits](pcm-simulate-continuous.md) | [Fit BM, OU, and EB](pcm-fit-continuous.md); [reconstruct ancestors](pcm-asr-continuous.md) |
| Do changes in several traits tend to occur together? | [Multivariate traits](pcm-simulate-multivariate.md) | [Estimate evolutionary covariance](pcm-fit-multivariate-continuous.md) |
| How do gains, losses, and directional rates shape a character? | [Discrete CTMC traits](pcm-simulate-discrete.md) | [Fit ER, SYM, and ARD](pcm-fit-discrete.md); [reconstruct states](pcm-asr-discrete-ctmc.md) |
| What information is lost when a continuous tendency is recorded as ordered categories? | [Threshold characters](pcm-simulate-discrete-threshold.md) | [Fit liability models](pcm-fit-discrete-threshold.md) |
| Can observed tips reveal unobserved differences in evolutionary rates? | [Hidden-rate characters](pcm-simulate-discrete-hidden.md) | [Compare hidden and ordinary models](pcm-fit-discrete-hidden.md); [reconstruct regimes](pcm-asr-discrete-hidden.md) |
| Does one character's state affect another's gain or loss rate? | [Correlated binary characters](pcm-simulate-discrete-correlated.md) | [Compare independent and dependent evolution](pcm-fit-discrete-correlated.md) |
| Can we recover a predictor effect when relatives also share residual variation? | [Gaussian responses: PGLS](pcm-simulate-pgls.md) | [Fit a comparative regression](pgls.md) |
| How do ancestry and observation noise affect counts, occurrences, or proportions? | [Non-Gaussian responses: PGLM](pcm-simulate-pglm.md) | [Assess the supported fitting approximations](pcm-pglm.md) |
| What evolutionary histories could connect observed discrete states? | [Conditional stochastic maps](pcm-simulate-stochastic-map.md) | [Summarize gains and losses on branches](pcm-stochastic-mapping.md) |

The first eight generators create new observations from supplied parameters. Regression generators also condition on supplied predictors; they do not generate those predictors automatically. Stochastic mapping starts with observations and a fitted model, and samples compatible histories while keeping the fitted parameters fixed.

## Follow one realization from simulation to analysis

Each method page begins with a biological question and an example process. Draw the resulting observations before fitting them: a tree with [tip tiles](anno-add-tip-tiles.md), [tip markers](anno-add-tip-markers.md), or [tip bars](anno-add-tip-bars.md) helps reveal clustering, rare categories, and variation among species. Use [stochastic-map overlays](anno-add-edge-stochastic-map.md) when the result actually includes sampled branch histories.

Keep the complete simulation as **known truth**, then select the observations an empirical study would have collected. Internal node values, hidden regimes, and threshold liabilities usually belong in the reference data, not the fitting input. Comparing those saved values with [ancestral reconstructions](pcm-ancestral-state-reconstruction.md) is a separate experiment from estimating rates or regression effects.

One realization makes a model tangible. To measure bias, coverage, power, or failure rates, repeat the experiment. [Design a simulation study](pcm-simulation-study.md) demonstrates independent replicates, a parameter-recovery summary, and Monte Carlo uncertainty.

## Shared input and output conventions

Branch lengths must be finite and nonnegative. Their units determine the units of evolutionary rates. A zero-length branch contributes no evolutionary change. The regression simulators normalize a working copy of the tree to root height one, so their variance parameters use that normalized scale. Model-specific root assumptions and units remain on the individual method pages.

Single-trait continuous and ordinary discrete generators return node-indexed Series. Multivariate, hidden-rate, correlated-character, and threshold generators return DataFrames with separate columns for their components. Most trait generators include internal nodes by default; `tips_only=True` restricts output to tips. With `inplace=True`, their features are also stored on the tree for drawing, with internal values missing when only tips are stored. Regression responses instead use tip names and are not automatically stored on the tree. Mapping returns segment and node-state tables for one or more histories.

Preserve pandas objects and their feature metadata when transferring data. Category order, including absent states, can matter to both inference and legends. See [feature metadata](core-data.md#feature-metadata) for details. A categorical column's declared order does not reveal the generating transition rates or threshold locations to a fitter.

## Reproducibility and independent replicates

The simulation methods accept an integer `seed`, a NumPy `Generator`, a `SeedSequence`, or `None`. Repeating an integer seed with unchanged inputs restarts the random stream. Reusing a Generator advances it. Child streams from `SeedSequence.spawn` are useful when each replicate needs its own reproducible seed; the [study tutorial](pcm-simulation-study.md#generate-independent-replicates) gives a working example.

A usual trait-simulation call produces one realization, even if its output has several correlated columns. Stochastic mapping can produce multiple conditional histories in one call through `nreplicates`. More histories reduce sampling error in their summaries; they do not include uncertainty in the fitted parameters automatically.

## Evidence and scope

The [simulation validation records](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_simulation) compare generated distributions with independent analytic expectations. Individual tutorials identify the checks relevant to their models. Correct simulation of a specified process does not imply that its parameters can always be recovered from a small dataset.

The linked analysis pages describe their own validation and limitations. Some generators support models broader than the available fitters, notably general multivariate OU dynamics and some PGLM links. Match the simulation and fitting assumptions when measuring recovery, or identify their mismatch as the subject of the experiment.

## References

- Felsenstein, J. (1985). [Phylogenies and the comparative method](https://doi.org/10.1086/284325). *The American Naturalist*, 125, 1–15.
- Pagel, M. (1999). [Inferring the historical patterns of biological evolution](https://doi.org/10.1038/44766). *Nature*, 401, 877–884.
