# Advanced PGLS implementation and validation plan

Develop four extensions in sequence: multivariate PGLS, hierarchical PGLS with predictor and response uncertainty, phylogenetic threshold regression, and a restricted phylogenetic structural equation model. Each extension receives an independently executable Cookbook example based on a common simulated flower pigmentation experiment. Standard PGLS and discrete threshold tutorials receive brief routing links only.

This is a development specification. The first multivariate PGLS milestone is now implemented, with `pgls_multivariate()`, `simulate_pgls_multivariate()`, joint null-bootstrap tests, a shared synthetic flower generator, and the first Cookbook. See the [implementation and validation record](pgls_extensions/README.md) for completed checks and scientific limits. The hierarchical API is now implemented with a replicate observation model, a known-error summary route, and conditional population prediction; its [validation record](pgls_hierarchical/README.md) distinguishes numerical checks from calibration studies and remaining confirmation work. The fixed-predictor threshold API is now implemented with exhaustive partition enumeration and a whole-search continuous-null bootstrap; see its [validation record](pgls_threshold/README.md) for the supported scope and calibration evidence. The structural-equation API remains a proposal. Existing evidence for one extension does not validate another.

## Scientific scope and sampling

The motivating experiment samples more than 30 Pedicularis species, with three independent plants per tissue for RNA-seq, independent plants for LC-MS, and independent specimens for calibrated photographs. Measurements are from the same population per species. LC-MS measures entire developing flower buds sampled after color becomes visible. There are no region-specific chemistry measurements. Preserve image developmental stage separately; mature flower appearance is not automatically contemporaneous with bud chemistry or expression.

The estimand is an association among sampled population means across the phylogeny. With one population per species, species and population effects are inseparable. Different assay replicates are not paired by ordinal replicate number. Whole-bud pigment coexistence is not evidence for coexistence within cells. Transcript expression is not a direct measurement of TF activity, enzyme activity, or flux.

Sampling includes repeated color transitions. Validation should represent repeated transitions and assess whether associations generalize across clades. Outcome-enriched sampling does not estimate pigment prevalence across the genus; simulations must separately assess inference under any specified ascertainment scheme.

TF annotation, read quantification, orthology inference, cross-species normalization, and image segmentation remain external workflows. Toytree accepts processed measurements, labels, uncertainty, and model specifications. Retain all replicates and annotation confidence. Transcript absence in an assembly is not zero expression. The initial Gaussian models accept continuous log-scale expression and quantified positive pigment measurements; censoring and true zeros require an explicit observation model, not automatic pseudocounts.

## Existing components and compatibility

- `toytree/pcm/src/phylolinalg/pgls.py`: formula alignment, Pagel lambda, scalar Gaussian regression, result conventions, response SEs, pruning bilinear forms, and bootstrap records. Known response-error fitting currently uses dense covariance algebra.
- `toytree/pcm/src/phylolinalg/pgls_bayesian.py`: optional Bayesian scalar PGLS, parameter transforms and model adapter patterns.
- `toytree/pcm/src/traits/_multivariate_gaussian.py`: dense tree geometry and Gaussian covariance primitives in tip-major order. Its evolutionary rate and branch-unit conventions differ from root-height-normalized PGLS and must not be silently reused.
- `toytree/pcm/src/traits/fit_multivariate_continuous_ml.py`: multivariate trait-evolution validation patterns and labeled within-tip error blocks; it is not a regression API.
- `toytree/pcm/src/_bayesian_nuts.py`: optional CPU float64 execution, chain diagnostics, random streams, and incomplete-run retention. Scientific model densities belong in adapters.
- `validation/pcm_inference/README-pgls.md`: current scalar inference audit. Conditional intervals with estimated lambda undercovered in the recorded studies; bootstrap and Bayesian extensions have not been established as universal repairs.
- `docs/AGENTS.md`: canonical notebooks in `docs/src`, conversion with `docs/nb_to_md.py`, executed examples, rendered visual review, and validation reporting.

Keep `pgls()` and `pgls_bayesian()` signatures and scientific behavior stable. Add public functions through the lazy PCM export map and the existing tree API registration. Importing ordinary Toytree must not import Pyro or torch. Small-species dense calculations are the reference implementation; pruning optimization follows validated correctness, only if profiling justifies it.

## Shared numerical and data contracts

### Labels and dimensions

Use exact tip identity and unique response, predictor, and assay labels. Store covariance internally in tip-major order: `vec_row(Y)` concatenates all responses for tip 1, then tip 2. Therefore separable covariance is `C kron Sigma`. Test adapters against independently constructed covariance in a different ordering.

Expose retained and excluded tips, measurement masks, resolved design columns, response order, original tree height, and model fingerprints. An unlabeled covariance is accepted only when its ordering is explicitly documented. For the first multivariate release require complete responses and predictors; the hierarchical release adds explicitly masked missing assay observations. Never silently impute missing measurements or interpret missing uncertainty as zero.

### Tree covariance and scale

Construct a BM tip covariance K on a copy of the input tree, normalized by its original maximum root-to-tip height before observation filtering. Define `C_lambda = lambda K + (1-lambda) diag(diag(K))`. Permit rooted non-ultrametric trees, polytomies, and finite nonnegative branches when the resulting model covariance is nonsingular. Do not mutate the supplied tree.

Initially support lambda fixed at a permitted value, and estimated lambda on explicit bounds within [0, 1]. Record the bounds; this is narrower than some existing frequentist PGLS bounds. Scalar-reduction checks use matched support and normalization. Do not add an independently estimated between-species nugget alongside free lambda: their separation can be unidentified, particularly on ultrametric trees. Within-population sampling variance is a distinct replicate-level component.

Use one phylogenetic kernel shared across responses in each initial extension. OU and equation-specific kernels are later work. Keep covariance SPD for interior likelihoods; identify and report boundary or singular likelihood cases rather than adding hidden jitter. Specify any zero-branch approximation explicitly and test its limit.

### Results and predictions

Return named coefficient matrices, coefficient covariance or posterior draws, residual trait covariance, covariance parameters, likelihood objective, nominal parameter count, diagnostics, boundary information, and failed optimizer or bootstrap records. Distinguish ML from residual-df covariance estimates; do not silently mix them. REML is deferred. Across fixed-effect designs compare ML likelihoods, not future REML likelihoods.

Prediction has three separate meanings: conditional population means, a new plant from a sampled population, and a withheld species with known placement. Implement and name the conditioning appropriate to each. Withheld-tip prediction uses training-to-test phylogenetic cross covariance, not just X_test B. Posterior predictive draws at observed tips are not cross-validation. Tree-ensemble sensitivity initially uses separate fits and explicit summaries, not unlabeled posterior pooling.

## Extension 1 Multivariate PGLS

### Model and inference

For n tips, q responses, and a full-rank n by p design X, fit `Y = X B + E`. Without observation error, `vec_row(E) ~ Normal(0, C_lambda kron Sigma)`. Include one intercept per response through the shared design. Initial designs share predictors across responses.

Optional known response uncertainty adds `blockdiag(S_1, ..., S_n)`, where each S_i is a labeled q by q covariance in squared/cross-response units. These are error covariances of the supplied population means, not individual-plant covariance matrices. Missing error blocks are errors when this option is supplied. Explicit zero blocks mean exact measurement.

Implement fixed-kernel no-error GLS and the full matrix-normal log likelihood first. Profile B and Sigma analytically where valid; estimate Sigma by ML for the likelihood. With known error blocks, fit the dense Gaussian likelihood and profile linear B conditional on covariance parameters. Optimize covariance parameters with multiple starts and explicit endpoint checks. Reject rank-deficient designs and unbounded or singular residual covariance; do not use a pseudoinverse as a substitute for identification.

Proposed API: `pgls_multivariate(tree, responses, formula, data, *, lambda_, lambda_bounds, error_cov, ...)`, with a right-hand-side formula such as `"~ tf_flower + stage"`. Separate response labels remove ambiguous Patsy multiple-response behavior. Proposed result type: `PCMMultivariatePGLSResult`.

Provide named linear restrictions on B and a joint TF test: H0 says all slopes for the TF are zero. Calibrate estimated-covariance likelihood-ratio tests by null parametric bootstrap, refitting null and alternative in every replicate. Retain simulation failures; do not compute a p-value from an undisclosed reduced denominator. Conditional Wald intervals remain explicitly conditional until calibration supports a stronger claim.

Opposite coefficient signs require joint evidence, not just a significant omnibus test. Frequentist output should offer a joint confidence region or simultaneous intervals when validated; Bayesian joint sign probabilities become available through extension 2. Genome-wide discovery corrects across screened candidates, not just across response columns.

### Numerical and statistical validation

- Independent dense Cholesky likelihood and whitened QR solutions on handmade trees; likelihood constants, vectorization, and coefficient ordering included.
- q=1 reduction to existing scalar PGLS with matched covariance, likelihood variance, and parameter support. Exact fixed-covariance coefficient inference checked independently.
- Response covariance with nonzero off-diagonal terms; known-error blocks; label permutations; branch rescaling; non-ultrametric and multifurcating trees; lambda endpoints; rank failures; empty or duplicate inputs.
- Matched fixed-kernel calculations in R using whitened multivariate regression; optimizer or bootstrap comparisons require separately matched implementations and assumptions.
- Repeated-sampling recovery of B, Sigma, and lambda; joint-null size; power for reciprocal and shared activation; interval coverage; residual rank and boundary frequency.

Release gate: independently verified density and GLS calculations, stable optimizer diagnostics, and a preregistered calibration report. A fit may be released with clearly qualified conditional intervals; a calibrated test claim requires the corresponding empirical gate below.

## Extension 2 Hierarchical PGLS with replicate uncertainty

### Model and inference

Represent latent population predictor means Z and response means Y with `Y = X(Z) B + U`. Put an explicit phylogenetic Gaussian distribution on continuous Z, with mean and covariance parameters and proper priors, and require U to be independent of Z. Initially fix the predictor kernel to BM, while response residual lambda can be fixed or estimated. Allow an explicitly fixed alternative predictor lambda for sensitivity, but defer simultaneously estimating separate predictor and response kernels until dedicated identification studies. Initially permit only affine functions of latent continuous predictors; fixed nuisance covariates remain supported. Ordinary categorical fixed covariates are permitted; nonlinear Patsy transformations of latent predictors are not silently supported.

Observed predictor and response measurements are noisy observations of their respective latent means. Accept either fully labeled summary means with supplied error blocks, or long replicate tables. The summary route treats error covariances as supplied quantities and states that approximation. The replicate route estimates and partially pools within-population biological variance rather than treating three-plant sample variances as exact.

Each assay has its own sample identifiers and variance model. Independent RNA, LC-MS, and image specimens share latent population means but no individual random effect across assays. Correlated gene or module measurements within an RNA sample can share an error block. Paired leaf/flower sampling, if present, requires explicit plant identity; do not infer pairing from replicate numbers. With three plants, start with diagonal or strongly regularized assay covariance, not an unrestricted species-specific matrix.

Initial public inputs are low-dimensional continuous predictors and responses, including externally constructed pathway scores. Uncertainty from learned module loadings is not automatically covered by supplying a score SE; keep weights fixed or explicitly refit them in validation. Learned factors and graph-regularized genome-wide regression are follow-up work, not a fifth extension hidden in this release.

For affine Gaussian models, analytically marginalize Gaussian population states where practical, conditional on B and covariance parameters, and recover latent states with Gaussian conditioning. Use noncentered latent representations only when marginalization is impractical. Sample coefficients, biological variance, predictor covariance, and lambda with the existing optional NUTS runner. Priors are specified in documented standardized units and resolved scales are stored. Specify proper Normal coefficient priors, positive scale priors, and an explicit regularizing correlation prior such as LKJ; record transforms and Jacobians. Never estimate the same scale separately in both a normalized kernel and its trait covariance. Reuse the Gaussian backend rather than implementing unrelated likelihoods for each extension.

Implemented API: `pgls_hierarchical(tree, responses, predictors, observations, *, assay_spec, covariates=None, priors=None, ...)`; the observation schema is one wide table per assay, with species/sample identifiers and measured trait columns. Result type: `PCMPGLSHierarchicalResult`. The initial partial-pooling implementation fixes the log-SD dispersion as a sensitivity setting; it does not estimate that hyperparameter. Include joint sign probabilities, latent population summaries, population and plant predictions, diagnostics for derived quantities, and prior sensitivity. No nominal frequentist interpretation is assigned to posterior sign probabilities.

### Numerical and statistical validation

- Independently verify the joint Gaussian density and analytically marginalized likelihood against explicit latent-state integration in small examples.
- Compare autograd derivatives with independent finite differences; check every transformed-prior Jacobian.
- Known-covariance conjugate cases, low-dimensional numerical quadrature, and convergence of marginal and explicit-latent formulations.
- Summary and replicate routes agree when supplied summary uncertainty is the sufficient known-variance reduction; they need not agree when biological variance is estimated.
- Near-zero predictor error approaches the matched fixed-predictor Bayesian model. Increasing replicate number reduces population uncertainty without increasing the number of evolutionary tips.
- Simulation-based calibration under the exact fitted prior and repeated-sampling evaluation at fixed biological parameters are separate studies. Report prior sensitivity and posterior coverage without asserting a universal improvement over ML.
- Replicate permutation invariance, unpaired assay behavior, explicit pairing, missing assay masks, pooling strength, variable replication, correlated within-assay error, and confounded variance components.

Release gate: verified likelihood/gradient, matched tractable posterior references, usable convergence diagnostics, and calibration for the supported low-dimensional regime. Defer censoring, raw count likelihoods, arbitrary latent transformations, and high-dimensional inferred networks to explicit subsequent projects.

## Extension 3 Phylogenetic threshold regression

### Model and inference

This is a threshold in an observed predictor, not the existing model in which observed categories arise by cutting an evolving latent liability. Use a separate API and state the distinction in both cross-links.

For a fixed continuous predictor t, compare `Y = X B + t b + E` with `Y = X B + I(t > tau) d + E`, under the extension 1 residual covariance. X contains an intercept and declared nuisance covariates but excludes a duplicate t term. These are alternative models, not automatically nested. Include an intercept/nuisance-only null when testing whether any TF association exists.

Use a shared threshold tau for multivariate responses and separate jumps d. For fixed observed t, all thresholds between adjacent distinct values induce the same partition. Enumerate admissible partitions, profile their Gaussian fits, and report the best partition plus its threshold interval. A displayed midpoint is only a representative, not a precisely estimated physiological cutoff.

Require a documented minimum group size, initially at least five tips per side. Record leverage, clade representation, near-tied partitions, covariance endpoints, and all failed candidates. Opposite jumps are a hypothesis assessed after fitting, not imposed to guarantee reciprocal results. Keep alternative segmented or sigmoid models outside the initial public contract.

Define `delta = 2(logL_threshold_best - logL_linear)`. Its null distribution is obtained by simulating from the fitted linear model, refitting both linear and every admissible threshold model for each bootstrap replicate. Searching TFs as well as thresholds requires calibration or correction for both searches. AICc on a searched cutoff is not the primary inferential gate. Use clade-held-out predictive density as complementary evidence; train and choose thresholds inside each fold.

Proposed API: `pgls_threshold(tree, responses, predictor, formula, data, *, min_group_size, lambda_, ...)`; proposed result type: `PCMThresholdPGLSResult`. Result methods expose the partition profile and bootstrap comparison records.

The first release treats t as fixed. A hard step in a latent noisy predictor creates a discontinuous target unsuitable for ordinary NUTS. Do not bolt this model onto extension 2 unchanged. First quantify fixed-predictor sensitivity to plausible error. A later extension must explicitly choose differentiable sigmoid regression, integration over threshold allocations, or a sampler with discrete moves; these are different models/algorithms needing new validation.

### Numerical and statistical validation

- Exhaustively check all partitions on small datasets against independent Gaussian fits; tied predictors, exact inequalities, inadmissible group sizes, and constant predictors.
- Compare fixed-threshold fits to extension 1 using an explicitly constructed indicator column.
- Bootstrap type-I error for linear generating models, including no association, strong association, phylogenetic predictors, noisy predictors, and one-clade separation.
- Threshold and group recovery under actual step models; near-threshold observations; weak or absent jumps; asymmetric group sizes; linear and sigmoid misspecification.
- Strong apparent grouping from one clade must be reported as lacking independent evolutionary replication; no synthetic transition count is inferred merely from the threshold partition.

Release gate: exact partition agreement and calibrated whole-search null size in the declared scenarios. The Cookbook calls supported outcomes switch-like associations, not molecular bistability.

## Extension 4 Restricted phylogenetic structural equation model

### Model and inference

Implement a small acyclic linear Gaussian model with specified edges. The main example is `TF -> pathway modules -> pigments -> color`, with optional predefined direct edges for alternative models. Do not build an unrestricted graph-discovery engine.

For species i, write `w_i = a + G w_i + u_i`, with topologically ordered G. Initial disturbances have covariance `C_lambda kron Omega` across species and variables. Set `H = (I-G)^-1`; the implied trait covariance is `C_lambda kron (H Omega H.T)`. Include declared fixed covariates in the mean and use the same replicate observation layer as extension 2.

Restrict Omega across causal stages: initial disturbances are independent between TF, pathway, pigment, and color stages. Predeclared sibling residual blocks, such as the two color coordinates, may correlate. Do not permit arbitrary predictor-outcome disturbance correlations that make directed slopes unidentified. Require an acyclic graph, a topological order, proper priors, bounded parameter count relative to species information, and numerical information/Jacobian rank checks on small specifications.

Fit jointly with the extension 2 Gaussian marginalization and optional Bayesian execution. Compute direct and indirect associations from each posterior draw, including products and sums across paths; do not multiply point estimates or independent interval endpoints. Model comparisons use explicit alternative graphs, shared observation assumptions, prior sensitivity, and held-out predictive performance. Markov-equivalent graphs need not be distinguishable observationally and must not be presented as resolved causal directions.

Proposed API: `phylo_sem(tree, graph, observations, *, assay_spec, residual_blocks, priors, ...)`; proposed result type: `PCMPhyloSEMResult`. Keep graph specification small and label-based; the initial graph schema need not add a graph-library dependency. Report path summaries, indirect associations, omitted-edge checks, residual dependencies, and prediction diagnostics.

### Numerical and statistical validation

- Compare implied means and covariance with independent path expansion and forward simulation. Verify likelihood/gradient and observation masking independently.
- One-equation reduction to extension 2 with matched predictor and disturbance kernels, including fixed BM for both; independent sibling outcomes reduce to the matched multivariate model.
- Recover direct paths, products of coefficients, and total associations under known graphs; assess intervals for indirect associations.
- Negative controls: common-cause confounding, omitted direct paths, correlated interstage disturbances, feedback, Markov-equivalent directions, and mislabeled assay pairing. Quantify failures rather than claiming the model solves them.
- Use matched lavaan calculations for simple Gaussian covariance/path fixtures with fixed phylogeny; comparisons to phylopath are limited to compatible equation-wise checks because its inferential contract differs.

Release gate: identified supported graph examples, verified covariance/likelihood, calibrated posterior computation, and honest interpretation under specified directional and disturbance assumptions. A better-fitting graph is not experimental evidence for direction.

## Shared simulated flower experiment

### Design and truth

Use a named synthetic dataset, for example `flower_pigment_switch`, with 40 tips, three RNA biological replicates per tissue, and three independent plants/specimens per other assay for the teaching configuration. LC-MS replication is a tutorial choice, not an assertion about the real dataset. Species are synthetic and the tree is not an inferred Pedicularis phylogeny.

Generate a rooted tree with several separated clades and a recorded seed. Evolve exogenous TF expression histories and Gaussian disturbances along branches. Include one active TF, one strongly correlated decoy, and a small catalog of independent or phylogenetically structured null TFs. Include leaf expression so flower-specific and baseline associations can be compared.

Generate 6-10 structural genes per pathway from fixed module loadings plus regularized gene-level noise. Fixed weights construct observed module scores; distinguish the generating module from its estimated score. Do not use candidate TFs in module definitions. Exact latent-module measurements also form an oracle fixture.

Generate log pigment means from the pathway variables and two calibrated-color-like coordinates from pigment means. The color map is an illustrative linear statistical relationship in synthetic units, not a physical spectral or image renderer. Independent specimen draws observe each assay. Store plant variation, quantification error, population truth, coefficients, and cross-assay independence separately.

Provide four named mechanisms on the same tree and sampling design:

1. Continuous reciprocal regulation: TF predicts opposite changes in the two pathways and corresponding pigments. This anchors Cookbooks 1, 2, and 4.
2. Shared activation: TF predicts both pathways positively; it prevents teaching the software to assume exclusion.
3. A genuine predictor threshold: the TF partition induces opposite pathway changes. This anchors Cookbook 3, with a companion continuous example where the threshold search should not receive strong support.
4. No conditional association: phylogenetic similarity or shared clade patterns can resemble regulation, but the declared conditional TF effect is zero. Include an explicit common-cause variant for SEM sensitivity.

For the teaching configuration, use a declared generating design with repeated shifts, for example six separated branch-level shifts affecting TF expression. Record shift locations as simulation truth, not inferred observations. Do not choose a seed by its fitted p-value. A homogeneous BM baseline, one-shift scenario, and outcome-ascertained sampling scenario remain in validation to reveal covariance and selection sensitivity. Correct-model and shift-misspecified simulations must be labeled separately.

Store truth separately from analysis inputs. Reuse named truth parameters and sampling schema, not whichever version produces the most compelling plot. Freeze tutorial seeds before statistical confirmation. Teaching examples are excluded from calibration studies.

### Simulation implementation

Create a reusable production simulator for the supported multivariate Gaussian regression models, with labeled outputs and the established RNG contract. Put the composite flower generator in a reusable example module if that follows the package's example conventions, or expose it as a narrowly documented simulation configuration; notebooks must not contain repeated bespoke simulators.

Use a separate validation generator based on branch-incidence covariance and forward structural equations. It must not call the fitted likelihood, production covariance builder, or production flower simulator to establish recovery. Compare the independent and production distributions before relying on tutorial samples.

## Validation study and publication gates

Create `validation/pcm_inference/pgls_extensions/` with a machine-readable scenario manifest, independent references, study runners, compact per-fit records, and readable method reports. Use `tests/pcm/` for deterministic contracts and small reference tests. Expensive recovery studies and optional-backend confirmation belong in reproducible study runners; routine tests must not rerun a full scientific study.

Predeclare scenarios crossing species counts 32, 40, and 80; replication 1, 3, and 6; low/high phylogenetic covariance; balanced and clustered trees; predictor collinearity; uncertainty magnitude; heterogeneous plant variation; complete and masked assays; and correct/misspecified graphs. Use a targeted design rather than an unmanageable full factorial. Add real-tree scenarios when the Pedicularis tree becomes available.

For frequentist confirmation use at least 1,000 independently seeded outer datasets for each core null/calibration scenario, with a declared inner bootstrap budget and uncertainty from both levels. At probability 0.05, 1,000 outer datasets give Monte Carlo SE about 0.0069. Report binomial intervals, effect bias, RMSE, coverage, power, threshold partition recovery, optimizer failures, covariance boundaries, and runtime by model size.

Before confirmation, preregister an acceptable false-positive range such as 0.035-0.065 for nominal 0.05 and a corresponding 95% coverage range such as 0.93-0.97. Use equivalence-style binomial bounds and mark inconclusive results when Monte Carlo intervals do not resolve the range; increase replication rather than declaring success from an overlapping interval. Gates apply to the declared supported regime, not every misspecification case. Withhold calibrated-test claims on failure.

For Bayesian computation, begin with exact Gaussian/quadrature references, then at least 200 independent prior-predictive datasets per core low-dimensional SBC model, increasing the count when power or Monte Carlo uncertainty requires it. Use effective draws and simultaneous rank-ECDF envelopes; account for autocorrelation. Report divergences, incomplete runs, R-hat, bulk/tail ESS, and diagnostics for coefficients, variances, sign probabilities, and indirect effects. Fixed-truth coverage is a separate assessment. No posterior calibration claim comes from a single well-mixed example.

Validate the TF discovery workflow with a larger candidate catalog, correlated nulls, module estimation, and any candidate-selection step included in every simulation. Compare BH-adjusted joint tests with calibrated max-statistic procedures where appropriate and measure actual FDR and power under the simulated dependence. Correction across candidates and model searches is explicit; screening twice does not create independent confirmation.

Cross-validation withholds species or entire prespecified clades. Scaling, module learning if enabled, TF selection, threshold choice, and tuning use training data only. Use proper conditional phylogenetic predictions and retain fold uncertainty. Predictive success complements coefficient inference rather than proving causation.

Record package versions, source revision and local changes, seeds, truth parameters, fit settings, priors, exclusion rules, timings, all failures, and study hashes. Cap model size and expose practical cost limits after benchmarking. Do not generalize a dense-versus-pruning timing to a package-wide speed claim.

## Cookbook documentation plan

Add a comparative genomics group under the existing Cookbooks navigation after each method passes its publication gate. Proposed canonical notebooks and generated pages are:

| Notebook stem | Scientific question | Main model and demonstration |
| --- | --- | --- |
| `cookbook-pgls-multivariate-pigments` | Does a TF predict reciprocal or shared pathway changes? | Joint pathway and pigment regression, coefficient uncertainty, joint test, and repeated transitions |
| `cookbook-pgls-replicate-uncertainty` | Do noisy population expression estimates change the association? | Same continuous mechanism; naive means, known-error approximation, and hierarchical replicate inference |
| `cookbook-pgls-pigment-switch` | Is a threshold supported beyond a continuous relationship? | Threshold partition profile, whole-search bootstrap, genuine-step and continuous negative-control examples |
| `cookbook-phylo-sem-flower-color` | Which associations connect TFs, pathways, chemistry, and color? | Restricted graph, joint fit, indirect associations, and one omitted-path/confounding sensitivity |

Each notebook is independently executable and teaches one main example. Shared simulation calls keep setup short; the truth table remains available separately for comparison. Imports are separate cells, and fitting calls are standalone assignments. Draw the tree and observed traits before fitting.

Use the same narrative sequence: biological question; measurement units and sampling; model and assumptions; simulator and observed tree; explicit fitting call; diagnostics; estimates compared with truth; predictive or alternative-model check; practical interpretation; concise validation evidence; primary references. Keep detailed derivations and exhaustive contracts in API docstrings and validation reports.

Figures should include a tree with pathway/pigment/color tip annotations, paired pathway coefficient intervals, latent versus observed population estimates, a threshold partition profile, and a small directed graph with indirect-effect intervals. A correlated-decoy example should show unresolved candidate identity honestly. Render synthetic color swatches as illustration, without presenting them as reconstructed calibrated photographs.

Add only a short advanced-examples paragraph to canonical `pgls.ipynb` and `pgls-bayesian.ipynb`. Link the threshold Cookbook from the latent-liability threshold tutorial with one sentence explaining the distinct predictor-threshold model. Link the SEM example from PGLS and the Cookbook group. Do not move advanced model explanations into the basic tutorials.

Execute changed canonical notebooks and convert only their outputs with `docs/nb_to_md.py`. Build documentation, inspect all figures/tables at narrow widths, and check links. Keep bulky chain caches and study products outside tracked tutorial assets. Publish validation summaries with scenario-specific qualifications; never fill the tutorial with development logs.

## Development sequence

1. Freeze scientific scope, input schema, covariance ordering, normalization, proposed result contracts, and simulation manifest. Deliver the independent Gaussian references and shared observation-schema specification before public APIs.
2. Implement extension 1 without response error, then with known response-error blocks. Add scalar reductions, independent likelihood tests, optimizer diagnostics, and the joint-null bootstrap.
3. Run extension 1 recovery/calibration confirmation; freeze the first teaching example; publish its Cookbook and short PGLS link only after the gate.
4. Implement extension 2 summary-error inference, then replicate variance pooling and assay masks. Reuse optional execution infrastructure and add marginal-density, gradient, conjugate, and quadrature checks.
5. Run SBC and fixed-truth uncertainty studies; publish Cookbook 2 after the supported configuration passes diagnostics and declared evidence gates.
6. Implement extension 3 partition enumeration on extension 1, followed by linear-null bootstrap and clade prediction. This can proceed after extension 1 independently of extension 2; do not add noisy latent hard thresholds to NUTS.
7. Confirm threshold-search calibration and publish Cookbook 3 with its continuous negative control and a distinct threshold-section link.
8. Implement extension 4 restricted graph validation and implied covariance on extension 2's observation engine. Add one-equation reductions, independent path references, and indirect-effect calculations.
9. Run graph recovery and misspecification studies; publish Cookbook 4 with qualified directional interpretation.
10. Run relevant package regression tests, optional import checks, reproducibility and doc builds; review final API/docs together. Optimize only after a profiling-backed need. Learned pathway factors, network penalties, censoring, OU kernels, and uncertain hard thresholds require separate subsequent specifications.

Each implementation milestone is a reviewable change with its own tests and validation record. Preserve unrelated working-tree edits. Numerical agreement, sampler execution, statistical calibration, predictive performance, and biological interpretation remain distinct acceptance criteria.

## References and local evidence

- [Current PGLS inference audit](README-pgls.md).
- [Current Bayesian PGLS implementation](../../toytree/pcm/src/phylolinalg/pgls_bayesian.py).
- [Documentation instructions](../../docs/AGENTS.md).
- Ives, Midford, and Garland (2007), [Within-species variation and measurement error in phylogenetic comparative methods](https://doi.org/10.1080/10635150701313830).
- Rohlfs and Nielsen (2015), [Phylogenetic ANOVA and the EVE model](https://pmc.ncbi.nlm.nih.gov/articles/PMC4635652/).
- Tolkoff et al. (2018), [Phylogenetic factor analysis](https://doi.org/10.1093/sysbio/syx066), a foundation for a later learned-factor extension.
- van der Bijl (2018), [phylopath](https://doi.org/10.7717/peerj.4718), a related phylogenetic path-analysis approach with a different fitting contract.
