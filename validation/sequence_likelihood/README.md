# Numerical nucleotide models, pairwise likelihood, and sequence bootstrapping

## Supported behavior

`NucleotideModel` implements reversible JC69, K80, F81, HKY85, TN93, and GTR
models in A/C/G/T order. Generators have zero row sums, stationary probabilities
pi, detailed balance, and stationary mean rate one. Returned matrices and
parameter arrays are independent copies. Positive parameters are required;
numerically degenerate models are rejected. All-zero or reducible processes are
outside this first implementation.

`sequence_distance_matrix_ml` optimizes **only total pairwise distance**.
Substitution exchangeabilities and frequencies are fixed during each fit.
Alignment-wide and pairwise empirical frequencies are plug-in estimates, not
ML frequency estimates. Empirical partial observations contribute uniform weights
only to this composition estimate. Supplied proportions are validated using the
same tolerance as the formula-based sequence-distance function.

For observations permitting states S and T, the likelihood contribution is
`sum(pi[i] * P[i,j] for i in S for j in T)`. Compatible-state indicators do not
have to sum to one. They are neither independently sampled fractional bases nor
polymorphic genotypes. Fully unknown bases are removed from comparable pairs;
with the model fixed their contributions have no information about distance.
Integer site counts describe coverage, not effective statistical information.

The likelihood uses unordered site-pattern compression and the reversible
spectral decomposition. Near zero, `expm1` avoids cancellation. A 97-point
logarithmic scan brackets candidate minima; bounded scalar optimization refines
all detected local minima. Endpoints are checked explicitly. A flat mean
log-likelihood (range <= 1e-10), no comparable sites, numerical failure, or an
upper-limit likelihood within 1e-10 of the best are explicit invalid results.
The configurable search ceiling defaults to 10 substitutions/site and is allowed
between 1e-8 and 1e6. A zero optimum is valid. These checks are not a global
optimality proof or a confidence interval; almost-flat but finite results can
still be poorly determined.

Formula-based K80/TN93 distances are not generally the same estimator as fitting
one distance with fixed exchangeability ratios. Analytical equality is asserted
for the genuinely matching JC69 special case, not for all same-named models.

The older SymPy-based `maximum_likelihood.py` remains an unexported educational
prototype. The new numerical methods do not depend on it or mutate tree nodes.

## Independent validation

`tests/infer/test_sequence_likelihood.py` contains 77 focused tests covering:

- Q row sums, stationary mean rates, reversibility, stationary frequencies,
  semigroup composition, nonnegative transition probabilities, and agreement
  with independently evaluated `scipy.linalg.expm` over distances 0 to 1000.
- Nested-model generator reductions, exchangeability rescaling over 400 orders
  of magnitude, parameter validation, and independent returned arrays.
- Exact JC69 distances and recovery from independently exponentiated expected
  pair frequencies for all six models.
- Compatible-state sums for all **196 pairs** of the 14 usable symbols under
  each model, plus explicit enumeration along short ambiguous alignments.
- Zero optima, flat likelihoods, search-boundary estimates, optimizer failures,
  deletion, empirical-frequency reporting, row permutations, pairwise-frequency
  independence, and unchanged inputs.
- Seeded bootstrap column draws reconstructed independently, exact support
  frequencies, retained negative edges, per-replicate errors, no replacement
  draws, conditional denominators, and all-failed results.

`references.json` records 72 pair cases from **phangorn 2.12.1 / ape 5.8.1**:
six models, two ambiguity policies, two deletion policies, and three pairs.
The R reference calls `phangorn::pml` on a two-tip tree, with identical supplied
frequencies and exchangeabilities; R's scalar `optimize` fits the total path
length. This avoids assuming that a similarly named analytical distance fits
the same fixed model. Optimized lengths agree within 2e-7 and log-likelihoods
within 2e-8. Ordinary tests load saved fixtures and do not require R.

## Simulation evidence

`study.py` independently constructs generators and samples joint pair states
using SciPy matrix exponentials. It evaluates JC69, HKY85, and GTR under their
known generating parameters, at lengths 100, 1000, and 10000 sites and distances
0.05, 0.5, and 2.0, with 20 replicates per combination (seed 421).

`simulation.json` records all 27 conditions, versions, runtime, failure reasons,
bias, and RMSE. Of 540 fits, 535 returned valid estimates; five reached the search
boundary, all at 100 sites and generating distance 2.0. At that distance, RMSE
among valid fits was 0.525–0.556 with 100 sites and 0.048–0.074 with 10000 sites.
The recorded serial run took about 2.8 seconds on the development machine.

This small matched-model study illustrates loss of information at high divergence
and improvement with more sites; it does not establish universal recovery,
calibrated uncertainty, model robustness, or a speed advantage. Error summaries
exclude invalid fits, whose counts must be considered alongside them.

## Bootstrap interpretation

`bootstrap_sequence_tree` resamples original alignment columns together across
all taxa, estimates distances, and runs NJ or BIONJ. It preserves signed lengths
in the successful replicate trees. Consensus is computed from topology-only
copies, with unit drawing lengths and no artificial branch-length summaries.
Negative lengths are counted and warned about, not silently clipped or used to
exclude topologies.

The default raises if any replicate fails. `on_failure="report"` returns all
requested records, warns once, and labels support as conditional on success.
Failed replicates never become replacement draws or implicit votes against every
split. All failures give `consensus=None`. Site-wise exchangeability is assumed;
block/locus resampling, confidence intervals, and joint model fitting are deferred.

## Reproduction and regression status

From the repository root in the development environment:

```bash
python validation/sequence_likelihood/generate_references.py
OPENBLAS_NUM_THREADS=1 python validation/sequence_likelihood/study.py
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer/test_sequence_likelihood.py -q
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer tests/distance tests/core \
  tests/mod/test_rooting_hardening.py tests/mod/test_root_unroot.py -q
```

The complete inference/distance/core/selected-rooting regression run before four
additional focused edge-case checks had 831 passes, one skipped legacy alien-tree
test, and the known unrelated `TestToyTreeNodeMethods.test_node_height` failure.
That test attempts to place a tip above its parent, which the existing height
validation rejects. The 77-test focused suite, including those four new checks,
passes. No prior distance calls or NJ/BIONJ return types changed.

The likelihood and bootstrap notebooks were executed and saved. They demonstrate
successful fits first, then boundary and failed-replicate cases. The existing
sequence-distance tutorial links to both.

Documentation builds passed. Both tutorials were reviewed at 1280-pixel desktop
and 640-pixel narrow widths, including comparison trees, support annotations,
model tables, diagnostics, warnings, and local cross-links. Failure reasons are
printed without DataFrame truncation. The changelog records the new APIs.
