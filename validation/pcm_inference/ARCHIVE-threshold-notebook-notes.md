# Earlier threshold tutorial validation notes

These sections were moved out of the teaching notebook during release cleanup.
Their results remain part of the evidence; this is a historical record.

## Validation and current limitations

The implementation has independent Gaussian conditional/density checks, simulator and exact zero-branch checks, and posterior comparisons with small-tree numerical integration. A free-gap example is also checked against a separate scalar integral. Independent multivariate Gaussian quadrature now checks four- and five-category posteriors with two or three estimated gaps, including fixed roots and missing tips. The reference analytically integrates terminal liabilities on star trees and then integrates the root and log-gap priors, without calling the production sampler. Increasing its integration resolution changes posterior means by at most $1.1\times10^{-10}$ across the three stored examples; all four tested move schedules agree in both posterior means and second moments within their measured Monte Carlo uncertainty. These checks assess posterior location and spread, with separate autocorrelation-based error estimates for squared draws. Those sampling comparisons use measured Monte Carlo errors and require adequate effective samples, rather than treating every retained draw as independent.

Two kinds of matched R reference are stored with generators and version records. Thirteen `posterior` cases check rank-normalized R-hat, bulk/tail ESS and mean Monte Carlo errors, including unequal chain scales and discrete ties. Six `mvtnorm` Gaussian-rectangle cases check known-cut ancestral probabilities under matching root distributions, missing/internal observations and zero branches. Increasing the deterministic Miwa integration resolution checks numerical stability of those references.

These checks do **not** demonstrate that this fitter is as accurate or faster than `phytools::ancThresh`. A matching `ancThresh` setup has not been established for the continuous root and independent log-gap priors used here. Method names alone are insufficient for a comparison; liability scale, root treatment, cuts, observations, priors and effective sampling must agree.

The [reproducible validation record](https://github.com/eaton-lab/toytree/tree/fix/pcm-inference-hardening/validation/pcm_inference) keeps exact checks separate from recovery studies. The threshold study evaluates prior-generative calibration, rare/absent categories, missing/internal data, zero branches and paired prior sensitivity. It retains poor mixing and scores saved fits without resampling. The completed confirmation study is summarized below; its quick pilot remains available separately in the validation record. Prior-generative calibration follows the motivation of [Talts et al. (2018/2020)](#references). The small-tree checks alone establish no general coverage or mixing guarantee.

This first implementation supports **one ordered character with BM liability evolution**. It does not fit OU liabilities, correlated liabilities, observation misclassification or uncertain trees. Posterior intervals integrate uncertainty in the sampled root/cuts, conditional on the fixed model assumptions. They do not turn an unmeasured liability into an observed historical fact.

Execution is also checked independently of posterior calibration: frozen pre-refactor draws agree exactly with serial, parallel, persistent, and resumed runs in the same numerical environment. Tests interrupt warmup and sampling, terminate a worker process, and check corruption and conflicting writers. Batched diagnostics reproduce the scalar calculations and stored R diagnostic references. These checks establish that execution options preserve the inference calculation; they do not change the mixing outcomes summarized below. The reproducible [infrastructure benchmark](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/benchmark_threshold.py) measures sampling, summary, reconstruction, and storage costs separately.

A separate storage check summarized a 500 MiB mapped trace with approximately 155 MiB peak process memory, including Python and imported libraries. Reading mapped columns in small row ranges keeps resident file pages bounded as well as the numerical work arrays. This checks storage and summary behavior; the posterior calibration evidence remains the confirmation study below.

### Comparing the optional joint moves

The joint sampler has additional exact-target checks: independent density/Jacobian calculations, a free-root/free-cut posterior integrated by two-dimensional quadrature, and stationary moments of independently generated prior draws. Both samplers pass the same six stored R Gaussian-rectangle comparisons. Parallel and resumed joint runs preserve their seeded draws and acceptance counts.

A separate [paired study](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-blocked.json) completed **80 fits**. It used 16 difficult or control datasets selected from the earlier confirmation study before evaluating the new sampler, followed by 24 fresh, unselected prior-generated datasets. Each dataset was fit once with each sampler using independent reproducible chain streams and matching model settings.

| Dataset group | Gibbs mixing passed | Joint-move mixing passed |
| --- | ---: | ---: |
| 16 saved stress/control datasets | 7/16 | 13/16 |
| 24 fresh prior-generated datasets | 22/24 | 24/24 |

Across the saved stress cases, the median ratio of parameter bulk ESS per second was **3.89** in favor of joint moves, with **1.49 times** the median fitting time. The original worst case, `threshold/ordered_sbc/28`, improved from a maximum R-hat of 1.086 and minimum bulk ESS of 54 in the paired Gibbs rerun to 1.001 and 3,343 with joint moves. Three stress cases still failed the joint sampler's mixing rule.

The easier fresh cohort tells a different part of the story: its median parameter ESS per second ratio was **0.72**, with **1.73 times** the fitting time. Both samplers' root intervals covered the generating value in 24/24 datasets; log-gap intervals covered it in 15/16 ordered datasets. This is a small calibration check with coarse rank bins, not evidence of universally correct coverage. Root/cut mean differences were below 3.71 combined Monte Carlo standard errors across the study. Ancestral probability differences were below 3.19 combined MCSE where defined; unvisited-state MCSEs remain explicitly undefined in the report.

These results support offering joint moves for difficult ordered-trait fits, while retaining **Gibbs as the default**. Joint moves often help coupled root/cut uncertainty, but incur overhead and do not generally improve binary fits. Timing was measured under concurrent local workloads. Compare diagnostics and effective samples per second for the actual analysis rather than choosing a sampler from acceptance counts alone.

### Which joint moves should be used?

Adding a proposal has two effects: it can reduce dependence between successive draws, and it takes time to calculate. An acceptance fraction measures neither of these effects by itself. We therefore compared Gibbs, scale only, translation only, and both moves on the same **32 development datasets**, using separate reproducible random streams for each fit. These include difficult earlier examples and new four- and five-category cases with fixed or estimated roots.

The criterion was fixed in advance: compute the smallest bulk effective sample size among active coordinates per fitting second, compare it with Gibbs on the same dataset, and take the geometric mean of these ratios across datasets. Giving each dataset one ratio avoids letting a tree with many nodes dominate the comparison. All complete fits remain included, even when their mixing checks fail.

| Added moves | Relative efficiency | Mixing passed at 2,500 sweeps |
| --- | ---: | ---: |
| None (Gibbs) | 1.00 | 4/32 |
| Scale | 1.40 | 4/32 |
| Translation | 1.89 | 7/32 |
| Both | 2.04 | 9/32 |

The result supports retaining **both moves in `sampler="blocked"`**, while Gibbs remains the default. This is a development decision, not a claim that blocked sampling is always twice as fast: individual both-move ratios ranged from 0.33 to 64.73, and the short runs left many chains poorly mixed. The [frozen selection](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/threshold-move-selection.json) and [development report](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-moves-development.json) preserve the decision and its data. The public sampler and its saved random streams are unchanged.

### Subtree updates and bounded sampling

Moving several related liabilities together is a plausible way to reduce dependence between successive draws. We tested four subtree translations per sweep and a schedule that covers different subtree sizes, comparing their effective samples per CPU second with the historical single-translation sweep. A 12-dataset development panel was followed by 32 fresh datasets at 64 and 128 tips; all **100 fits** completed and their saved draws passed an independent audit.

| Fresh datasets | Gibbs mixing passed | Four subtree translations |
| --- | ---: | ---: |
| 64 tips | 9/16 | 9/16 |
| 128 tips | 5/16 | 6/16 |

The four-translation alternative achieved **0.92 times** the reference coordinate efficiency overall. Among the 26 paired datasets with defined ancestral-indicator minima, its probability efficiency was **0.65 times** the reference. Extra updates therefore do not provide a general improvement, and **the public samplers remain unchanged**. Pilot timings set approximately comparable computational budgets; actual fitting times differed and are retained in the [confirmation report](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-subtrees-confirmation.json). These are small, heterogeneous cohorts, and the failures remain part of the results.

The independent correctness checks also exercise trees with internal branches. Gaussian conditioning supplies analytic posterior means, variances, and cross-node moments for a known tip category. A separate clade-marginalization calculation checks subtree updates jointly with two estimated threshold gaps under fixed or estimated tree roots. Both experimental schedules agree with these targets within their measured Monte Carlo uncertainty. The [archive audit](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-subtrees-confirmation-audit.json) separately verifies observation constraints, stored parameter summaries, and category probabilities.

These results support **explicit diagnostics and bounded extensions**, rather than a universal sweep count for a given number of tips. The default four chains and 10,000 sweeps are a starting point. A larger `max_steps` allows additional exploration while preserving a clear stopping budget; it cannot guarantee that every coordinate or category probability will pass. In particular, unvisited categories require care even when the continuous liabilities appear well sampled.

### Conditional probabilities and the collapsed-sampler experiment

The default conditional-probability estimator is checked against independently assembled Gaussian precision matrices and numerical interval integrals, including very narrow and extreme-tail intervals. Tests cover observed internal nodes, missing observations, exact zero edges, and a fixed root with estimated cuts. Posterior ancestral probabilities are also checked against the stored R Gaussian-rectangle references under matching assumptions.

A repeated experiment used **24 independent fits** of a small model whose root-category posterior can be integrated independently. All fits passed coordinate diagnostics. Conditional averaging reduced the observed root-probability RMSE from **0.00688 to 0.00383**, **0.00689 to 0.00358**, and **0.00224 to 0.00034** for its three categories. Its measured repeat-to-repeat variation was consistent with the reported Monte Carlo errors; every conditional estimate was within 2.13 MCSEs of the reference. These results support the estimator without promising the same improvement on every tree.

We also tested a private sampler that integrates out terminal liabilities before updating internal liabilities and cuts. It passed independent posterior-target checks, but its **24-fit difficult/control comparison** did not justify replacing Gibbs: it passed coordinate checks on 3/12 datasets versus 5/12 for Gibbs, and achieved 0.16 times the minimum-coordinate efficiency per CPU second. It remains a research prototype; no larger confirmation study was launched. The public sampler options are unchanged.

The [validation record](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README.md#conditional-ancestral-probabilities-and-terminal-marginalized-prototype) links the compact reports and reproducible study scripts. The R comparisons establish agreement with matched posterior targets, not an R speed or scalability advantage.


## Detailed BM validation discussion retained during tutorial simplification

The following text records the previously published study discussion. The compact tutorial links the same reports; these historical measurements have not been rerun or relabeled.

<a id="validation-and-current-limitations"></a>
<a id="comparing-the-optional-joint-moves"></a>
<a id="which-joint-moves-should-be-used"></a>
<a id="subtree-updates-and-bounded-sampling"></a>

## Validation and practical scope

The supported implementation fits **one binary or ordered character under Brownian liability evolution**, with Gibbs sampling by default and optional blocked moves. Its validation checks the posterior calculation, the reported numerical uncertainty, and the behavior of complete analyses. The [current validation summary](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/README-threshold.md) links the independent references and saved studies; the [research archive](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/research/threshold/README.md) records alternative algorithms and their outcomes separately.

### Independent mathematical and R references

Gaussian conditional distributions and density calculations check the liability updates independently of the fitter. Small-tree numerical integrals check posterior means, variances and ancestral probabilities. Four- and five-category references integrate over two or three estimated gaps, including fixed roots and missing tips. These comparisons test posterior spread as well as location and account for autocorrelation when measuring Monte Carlo error.

Two sets of stored R fixtures provide further independent checks. Thirteen cases from `posterior` verify rank-normalized R-hat, bulk/tail ESS and mean Monte Carlo errors. Six `mvtnorm` Gaussian-rectangle cases verify ancestral probabilities with known cuts, matching root distributions, missing/internal observations and exact zero branches. The fixtures include integration-resolution and package-version records. These are comparisons with matched mathematical targets; they do not establish an accuracy or speed ranking against an R threshold fitter.

### Reliable execution and conditional probabilities

Frozen seeded draws agree exactly across serial, parallel, persistent and resumed runs in the same numerical environment. Tests exercise interruptions during warmup and sampling, worker failure, conflicting writers, damaged checkpoints and exact zero-edge constraints. The release cleanup preserves both supported kernels and their checkpoint versions; retired experiments cannot be resumed accidentally as a different public sampler.

The default conditional-probability estimator is checked against independently assembled Gaussian precision matrices and numerical interval integrals, including very narrow and extreme-tail intervals. In **24 independent fits** with an independently integrated root-category target, conditional averaging reduced the three categories' observed RMSE from **0.00688 to 0.00383**, **0.00689 to 0.00358**, and **0.00224 to 0.00034**. Repeat-to-repeat variation agreed with the reported Monte Carlo errors. This supports both the estimator and its precision diagnostics. [Robert and Roberts (2021)](#references) explains the conditional-expectation principle.

### What users should expect

The studies below retain difficult datasets and failed mixing checks. The default four chains and 10,000 sweeps are a starting budget; neither tree size nor successful completion guarantees sufficient sampling. Use the diagnostics for the quantities needed in your analysis, extend sampling when appropriate, and examine prior sensitivity when categories are rare or absent.

Posterior intervals incorporate uncertainty in the sampled root and cuts, conditional on the supplied tree, fixed diffusion and other stated assumptions. The model does not currently fit OU liabilities, correlated characters, observation misclassification or tree uncertainty. An inferred liability remains a model-based reconstruction of an unmeasured quantity.

### Independent confirmation of the joint-move choice

After selecting the schedule, we fitted **256 new datasets with both samplers**, for 512 fits. The design crosses 16/64 tips, four tree shapes, two through five categories, fixed/estimated roots, and ordinary, missing/zero-edge, rare-category and absent-category scenarios. Every fit requested four chains of 4,000 sweeps, with 1,000 warmup sweeps and thinning by two. **All 512 fits completed**, and every saved observation constraint passed an independent archive audit.

| Tree size | Gibbs mixing passed | Joint-move mixing passed |
| --- | ---: | ---: |
| 16 tips | 120/128 | 125/128 |
| 64 tips | 43/128 | 56/128 |
| Combined | 163/256 | 181/256 |

The broader comparison gives a more modest efficiency result than development: the geometric mean ratio was **1.03**, and the median ratio was **0.96**, for minimum bulk ESS per second relative to Gibbs. Median fitting time was **1.33 times** that of Gibbs. Joint moves helped more datasets pass mixing checks, but their overall efficiency was close to the reference sampler. **Gibbs therefore remains the default.** The 64-tip results also show that 4,000 sweeps often need extending, regardless of sampler choice.

Prior-generated and missing-data scenarios assess calibration under the fitted priors. Known roots are excluded from root coverage; star trees have no nonroot ancestor for the internal-liability check; additional gaps appear only in models with enough categories. All complete fits contribute, including mixing failures. Both samplers had the following coverage counts for their 95% posterior intervals:

| Quantity | Covered / datasets | Empirical coverage |
| --- | ---: | ---: |
| Estimated root liability | 63/64 | 98.4% |
| First log gap | 90/96 | 93.8% |
| Second log gap | 62/64 | 96.9% |
| Third log gap | 28/32 | 87.5% |
| Prespecified internal liability | 91/96 | 94.8% |

These are finite-study measurements. For example, the third-gap coverage estimate of 28/32 has a binomial 95% confidence interval of approximately **71.0%–96.5%**. That interval describes uncertainty in the measured coverage fraction. The report also retains coarse calibration ranks and normalized bias/RMSE. Gibbs internal-liability ranks were [14, 16, 17, 33, 16], versus [17, 19, 19, 22, 19] with joint moves; the uneven Gibbs histogram remains visible alongside the mixing failures.

The fixed-truth stress cases answer a different question: what happens when the observations give little information about a gap? This study uses a standardized log-gap prior `Normal(-0.5, 0.7²)`, which is more concentrated than the tutorial's default. In the absent-category scenario, a generating gap of eight lay outside the first-gap 95% interval in **all 48 ordered datasets**, for both samplers. Later unobserved gaps also remained strongly influenced by their priors. These outcomes make prior-sensitivity analysis particularly important when a category is absent; running a chain longer cannot supply information missing from the observations.

The independent audit recomputed **1,792 parameter means and interval endpoints** and **15,104 ancestral probability vectors**, and checked **113,472,000 scalar observation constraints**. The largest parameter-mean difference was below $1.5\times10^{-14}$; ancestral probabilities agreed exactly. This establishes the integrity of the saved calculations while leaving finite-chain mixing as a separate requirement. The [confirmation report](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-moves-confirmation.json) and [archive audit](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-moves-confirmation-audit.json) retain every fit and its provenance.

### What longer chains and larger trees establish

The three earlier datasets that failed mixing checks with joint moves were revisited with independent random seeds and checkpoints at 10,000 and 40,000 sweeps. **All six 40,000-sweep fits passed**, counting both Gibbs and blocked sampling on each dataset. Across those fits, maximum R-hat was below 1.003 and minimum bulk ESS exceeded 1,400.

| Dataset | Earlier blocked maximum R-hat | New blocked maximum R-hat at 40,000 | New minimum bulk ESS |
| --- | ---: | ---: | ---: |
| Binary | 1.0138 | 1.0018 | 2,579 |
| Absent upper category | 1.0132 | 1.0019 | 2,313 |
| Rare upper category | 1.0124 | 1.0019 | 2,406 |

The new blocked repeats already passed at the 10,000-sweep checkpoint; two of the Gibbs repeats needed the extension. This distinction matters: independent runs can differ in how quickly they explore a posterior. The result supports checking multiple chains and extending a run when needed, rather than treating one fixed sweep count as sufficient for every dataset. The [long-run report](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-moves-long.json) retains both checkpoints, and the earlier failures remain in their original report.

Separate short runs on balanced and asymmetric **256- and 1,024-tip trees**, with three or five categories, completed successfully. Peak process memory was approximately **149–158 MiB**, including Python and imported libraries. All saved draws satisfied their observation intervals, and an independent audit exactly reproduced the saved ancestral category probabilities. This supports the implementation's computational and storage behavior at these sizes.

These large-tree runs used only 1,000 sweeps, and **none passed the full mixing rule**. Computational feasibility and reliable posterior estimation are different requirements. A large tree may fit comfortably in memory while needing substantially more sampling. The [scaling report](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-moves-scaling.json) and [independent archive audit](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-moves-scaling-audit.json) keep these outcomes explicit.

### What the confirmation study shows

The earlier confirmation study used **384 datasets: 64 trees with 64 tips in each of six prespecified scenarios**. Each fit requested four chains of 10,000 sweeps, with 2,000 burnin sweeps and every fourth subsequent draw saved. **384 datasets completed and 300 passed the full mixing rule.** The prior-sensitivity scenario fits the same data under two priors and requires both fits to pass; the archive contains 448 posterior fits in total. Completion and adequate mixing are separate outcomes.

The scenarios include binary/ordered prior-generative calibration, fixed generating parameters with rare or effectively absent upper categories, paired alternative priors, and missing/internal observations with exact zero branches. Balanced, asymmetric, star and non-ultrametric trees are all included. Priors transform with branch units, and observations are never redrawn to obtain preferred categories.

The table includes all complete fits, including those that failed mixing checks. Root and gap coverage refer to **95% equal-tail posterior intervals**. Nonroot liability coverage first averages over ancestral nodes within each tree, then over trees; stars have no nonroot ancestors and remain in the root and parameter summaries. For the paired-prior scenario, coverage uses the default-prior fit, while the mixing count requires both fits to pass. Task time includes generation, fitting, summaries and archive writing under concurrent local load; it is not an R runtime benchmark.

The rank plot is a **coarse calibration diagnostic**, not a proof that every posterior is correct. Each independently generated dataset contributes one randomly chosen retained draw from each of four independent chains, giving ranks 0–4. Under ideal posterior sampling in the prior-generative experiment, these ranks have equal probability. The gray intervals quantify finite-dataset uncertainty for each bin separately; they are not a simultaneous confidence band. The plotted counts include complete fits that failed mixing checks. The report also retains ranks for the binary and missing-data scenarios, a prespecified internal liability, and the mixing-passed subsets. Selecting only passing fits changes the collection of datasets and cannot establish general calibration by itself. [Talts et al. (2018/2020)](#references)

**Completion is not enough to trust a posterior summary.** Of 384 datasets, 300 passed the complete mixing rule; counted individually, 347 of 448 posterior fits passed. Asymmetric trees accounted for 58 of the 84 failing datasets. The largest failure was an ordered-trait example with no observed low-category tips: its maximum R-hat was about 1.26 and minimum bulk ESS about 12, despite all requested sweeps finishing. Its posterior summaries need further sampling assessment. These failures remain in the evidence rather than being replaced by easier simulations.

Coverage also needs a denominator and a model context. In the ordered prior-generative scenario, the root's 95% interval covered its generating value in **58/64 datasets (90.6%)**, with a binomial interval of approximately 80.7–96.5% for that empirical coverage fraction. Restricting to the 47 mixing-passed datasets gives 41/47 (87.2%); this is a different subset, not evidence that passing diagnostics worsens an analysis. Mean nonroot liability coverage across all complete datasets ranged from about 94.2% to 96.4% across the six scenarios. Those finite-study outcomes do not establish universal 95% coverage, and the fixed-parameter rare/absent scenarios are not prior-generative calibration experiments.

The absent-category case illustrates why coverage and precision are different. The upper category was absent from **all 64 datasets** when the generating gap was eight in standardized branch units. Every gap interval contained eight, but the median posterior-mean estimate across datasets was only about 4.80; the mean estimation error was −3.25 and RMSE 3.30. Wide intervals can contain the truth while the gap remains weakly identified and sensitive to its prior. In the rare-category scenario, the upper category was absent in 31/64 datasets and gap coverage was 59/64. Neither scenario was redrawn to obtain more informative observations.

The paired prior comparison found an average ancestral category **total variation distance** of about 0.013, with a maximum dataset average of 0.102. For one node, this distance is half the sum of absolute differences between its category probabilities; zero means identical distributions and one means disjoint support. The study averages within each tree before averaging across datasets. Among the 41 pairs that passed both mixing checks, the mean was also about 0.013. These differences include Monte Carlo error, so small changes require care. A modest average does not make priors irrelevant: in one passing pair the posterior mean gap shifted by about 1.37 standardized liability units. Examine the quantities and ancestors relevant to the biological question.

The independent archive audit checked **448 posterior fits and 21,280 ancestral summaries**, including observation-interval support in **398,592,000 scalar liability draws**. Recomputed category probabilities and credible-interval endpoints agreed exactly with the saved summaries; the maximum mean discrepancy was below $3\times10^{-15}$. This verifies archive integrity and calculations from saved draws, not convergence to the target posterior.

The [confirmation report](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-confirmation.json), [archive audit](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-confirmation-audit.json), and separate [quick pilot](https://github.com/eaton-lab/toytree/blob/fix/pcm-inference-hardening/validation/pcm_inference/results-threshold-quick.json) retain configuration and source provenance. All confirmation fits used frozen commit `d4e69f6`; scoring reused the saved fits. Neither this study nor the matched R mathematical checks establish an accuracy or speed advantage over an R threshold fitter.
