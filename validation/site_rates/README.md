# Fixed site-rate mixture validation

This stage adds `toytree.infer.SiteRateMixture` and the optional `rate_mixture`
keyword to sequence simulation, pairwise likelihood distances, tree likelihood,
and fixed-topology sequence fitting. Workflow distance/fit options and likelihood
bootstrapping forward the same object. Analytical distance corrections are
unchanged and do not accept mixtures.

## Scientific contract

A category is drawn independently for each site and applies across its entire
tree. The likelihood is `sum_k weight_k * Pr(site | tree, rate_k * Q)`;
logarithms are taken after this sum. It is neither an average of log likelihoods
nor a product of independently averaged branch transition matrices. Rates are
normalized to weighted mean one, preserving average substitutions/site as the
branch-length unit. Positive weights must sum to one within absolute 1e-12.
Zero rates are supported, but all-zero distributions are rejected. Input arrays
are owned and exposed as immutable tuples.

Mixture rates and weights stay fixed during fitting. Existing branch and
K80/HKY85 parameter optimization remains independently checked. This stage does
not estimate rate categories, their probabilities, a gamma shape, or an invariant
fraction. It does not implement site correlations, changing categories along
branches, indels, or topology search. No model-selection or confidence claims
follow from a higher likelihood under a supplied mixture.

The default remains homogeneous and preserves the original seeded simulation
stream. Existing return types and fields remain; full likelihood results add the
immutable mixture for reproducible rescoring, and full simulation results add
original-order generating categories and rates. These are not inferred site
assignments. `fitted_model` describes the substitution process, so rescoring a
mixture fit requires both `fitted_model` and `rate_mixture`.

## Implementation and independent checks

Tree calculations reuse one compressed alignment and one set of tree buffers.
A log-sum-exp pass marginalizes category likelihoods. A second pass uses category
responsibilities to weight edge/model scores; the branch derivative includes its
category-rate multiplier. Category-incompatible patterns, particularly variable
sites under a zero-rate category, have zero responsibility and do not produce
zero-division gradients. Fully unknown columns remain exactly zero in log space.
Impossible sites under every category remain impossible. Finite-difference,
optimality, and convergence checks remain unchanged.

`tests/infer/test_site_rates.py` contains 46 cases covering:

- Strict validation, ownership, normalization, and unrepresentable scaled lengths.
- Whole-tree enumeration of every ancestral assignment and category, using
  independent SciPy matrix exponentials, across all six substitution models.
- Zero, equal, slow/fast categories, partial observations, missing sites,
  impossible sites, singleton trees, unary chains, and root/category reordering.
- Independent finite differences for edge and model derivatives.
- Pair likelihoods versus two-tip tree likelihoods and a deterministic
  JC69 mixture calculation recovering the generating path length.
- Exact seeded homogeneous draws versus the original sampling algorithm,
  invariant-site behavior, category frequencies, and within-category JC69
  match-frequency predictions.
- Checked joint fitting, reusable fitted models/mixtures, unchanged input tree,
  and prepared bootstrap draws versus explicit column resampling.

The full inference suite completed with **824 passed, one existing skip**.
The broader inference/core/alignment/distance/modification/rooting/random-tree
run, before the final three additional mixture cases, had **1,813 passed,
one skipped, and one known unrelated failure**: the time-tree documentation
assertion requiring `Compatibility only` in `make-ultrametric`.
See `regressions.log` and `inference.log`. No inference test failed.

## Simulation study

`study.py` generates 3,000 JC69 sites on a fixed four-tip tree at seeds 12, 24,
and 48, with supplied relative rates .1 and 3 and weights .7 and .3. It compares
homogeneous length fitting with fitting the known generating mixture. Full
lengths, likelihoods and solver diagnostics are in `study.json`.

Mean absolute edge-length errors were .0832, .0819, .0778 under homogeneous
fitting and .0155, .0163, .0276 under the supplied mixture. This is a small
matched-model demonstration, not a guarantee of empirical performance. The
correct topology and mixture were supplied; neither was recovered from data.
Finite sequence sampling prevents exact length recovery.

## Scaling measurements

`benchmark.py` records warm-up plus three fresh-process repetitions per case,
with one BLAS/OpenMP thread and a five-minute limit. Each repetition times ten
likelihood calls and ten likelihood-plus-edge-gradient calls after warm-up.
These are kernel timings, not full fitting times. All 24 processes completed
without warnings. The same 1,000-site homogeneous JC69 alignment is used across
category counts for each tree size; category rates span .1 to 3 and are then
normalized. `environment.json` and raw rows record software and hardware context.

| Taxa | Categories | Likelihood seconds | With gradient seconds | Peak process MiB |
| --- | --- | ---: | ---: | ---: |
| 30 | 1 | .00339 | .01211 | 97.2 |
| 30 | 2 | .00681 | .03066 | 97.3 |
| 30 | 4 | .01365 | .06130 | 97.2 |
| 100 | 1 | .01157 | .04174 | 108.5 |
| 100 | 2 | .02318 | .10687 | 108.2 |
| 100 | 4 | .04681 | .25090 | 108.2 |

Likelihood work grows roughly linearly with categories in these cases. Gradient
calculations need the second weighted pass. Peak process memory includes Python
imports and setup and is nearly flat here; this does not imply constant memory
for arbitrary numbers of sites/categories. Pattern likelihood storage grows
with categories, while large node-state buffers are reused. Individual timing
variation is retained in `benchmark.jsonl`, including the noisier 100-taxon,
four-category measurements. Medians are generated by `summarize.py`.

```sh
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer/test_site_rates.py
OPENBLAS_NUM_THREADS=1 python validation/site_rates/study.py
OPENBLAS_NUM_THREADS=1 python validation/site_rates/benchmark.py
python validation/site_rates/summarize.py
```

## Documentation

The new `infer-site-rates` tutorial and linked `infer-sequence-models` and
`infer-sequence-tree` notebooks were executed and saved, published, and rebuilt.
The new figure was inspected at 1200- and 650-pixel widths. Tutorial likelihoods
and rates agree with executed output. Navigation and links direct readers to the
mixture's distinct assumptions and to the existing component tutorials.

[Yang (1994)](https://pubmed.ncbi.nlm.nih.gov/7932792/) develops category-based
approximations for rate variation across sites. The present stage implements
explicit fixed categories, not fitted discrete-gamma approximations.
