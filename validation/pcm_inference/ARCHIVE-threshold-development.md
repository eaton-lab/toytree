# Threshold development history

Historical milestone records; see [the current supported implementation and validation](README-threshold.md) first. Prototype module paths in these records refer to their original locations; the [research index](research/threshold/README.md) gives the current locations. Recorded results and source hashes are unchanged.

### Threshold execution, storage, and diagnostic infrastructure

The threshold fitter and reconstruction wrapper now accept `njobs=1`,
`storage_path=None`, `checkpoint_interval=1000`, and `resume=False`.
The model, priors, Gibbs updates, retained-draw schedule, and convergence
criteria remain the same. Ordinary calls still return in-memory arrays;
persistent fits return read-only NumPy memory maps. The result's
`get_liability_draws(nodes)` selects integer node indices without expanding
all nodes. No optional numerical dependency was added.

Each chain retains its original seed and random-number order. Persistent
checkpoints include the full latent state, RNG state, counters, and checksums
of committed draw blocks. A resume repeats the model and sampling settings,
uses `seed=None`, and interprets `nsteps` as the total target including the
original burnin. Changing workers or checkpoint spacing does not change the
samples. Each continuation writes a separate generation so previously returned
results remain valid; this intentionally retains older generations on disk.
Both coordinator and worker locks protect active writes. Ctrl-C asks workers
to stop between sweeps; after abrupt termination, uncommitted work is replayed
from the last durable state.

**180 final focused tests pass.** They include frozen pre-refactor binary and
ordered draws, exact serial/parallel/storage/resume comparisons, interruption
within warmup and after retained draws, a spawned worker's abrupt exit,
coordinator interruption, conflicting writers, damaged files, model/environment
mismatches, and selected-node access. Batched summaries preserve the scalar
finite-sample conventions and all stored R diagnostic fixtures, including ties,
constants, odd lengths, extreme units, and distinct autocorrelation patterns.
The frozen-draw fixture and its provenance are
`fixtures/threshold_gibbs_v1.npz` and `fixtures/threshold_gibbs_v1.json`.

The full integration run reported **2,919 passed, six skipped, and one failed**
(981.17 seconds). Its sole failure is the previously reproduced unrelated
`tests/network/test_major_tree_parser.py::TestMajorTreeParser::test_single_admixture_edge`
gamma-order assertion (0.49 versus 0.51). Subsequent focused checks cover the
final mapped-page refinements and three additional regression cases. No new
failure was introduced; the earlier baseline network record remains applicable.

The [computational benchmark](results-threshold-infrastructure.json) contains
12 cases: balanced and maximally asymmetric trees with 64, 512, and 4,096 tips,
using serial memory storage or two workers with persistent storage. Each uses
two chains of 400 sweeps, 100 burnin, thinning two, and three scalar/batched
summary timing repetitions on identical draws. All complete, and all fail the
mixing gate at this deliberately short duration. These are computational checks,
not new calibration evidence. Median summary speedups range from
**3.39 to 9.46 times** across these local runs. Other validation
was running on the host, so the raw timings are retained and no universal speedup
is claimed. Worker startup and storage/checkpoint overhead can make short
parallel runs slower. Reported peak RSS is for the case process, excluding
worker-process RSS; it is not total machine memory.

The separate [mapped-memory check](results-threshold-memory.json) summarizes
four chains x 2,000 synthetic independent draws x 8,191 liabilities: a
**499.9 MiB** mapped trace. Peak process RSS is
**154.6 MiB**, including the runtime and imported
libraries. All mean MCSEs are finite. An initial implementation with only
column chunking still faulted most mapped pages into memory; the final reader
copies bounded row ranges and releases mapped pages between them. Draw writing
and checksum verification also release pages in bounded blocks, independently
of the requested checkpoint interval. The numerical batch workspace targets
64 MiB, with at least one quantity when a single chain history exceeds that
budget. The memory check measures infrastructure behavior, not posterior mixing.

Reproduce the local measurements from the repository root:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.benchmark_threshold --output /tmp/threshold-benchmark.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.benchmark_threshold --memory-only --output /tmp/threshold-memory.json
```

Both threshold notebooks were updated and re-executed, preserving their existing
figures and adding parallel, persistent-storage, continuation, and selected-node
examples. The documentation build passes. Browser checks at 1365, 700, and
390 px confirm contained tables, no clipped figure labels, and references on
both pages. The fitting page retains six figures and reconstruction retains four.
Pyro/PyTorch integration and changes intended to improve mixing remain future work.

### Threshold ordered metadata and optional joint moves

Threshold simulation now publishes `feature_metadata` for its two output
columns. The expression feature has `state_labels` in increasing liability
order and `value_kind="categorical"`; the continuous liability has an explicit
empty metadata mapping. In-place storage replaces obsolete declarations when
feature names are reused. Both pandas transfer and tree copies preserve the
complete order, including unobserved states. Inference accepts that order or an
ordered pandas categorical dtype and rejects contradictory declarations. An
unordered categorical dtype needs an explicit scientific order. General
simulation attributes do not fix the generating root, cuts or diffusion in a
subsequent fit. Reconstruction attaches matching categorical/probability
metadata; MCSE tuples use descriptive `component_labels`, not probability
validation, and liability summaries remain continuous.

`sampler="gibbs"` remains the default and retains its frozen numerical stream.
`sampler="blocked"` appends joint scale and translation moves to each Gibbs
sweep. It is an optional transition kernel for the **same** posterior, not an
additional evolutionary model, a diffusion estimate, or an integrated-likelihood
approximation. Joint transformation methods provide motivation (Liu and Wu,
1999, [Parameter Expansion for Data Augmentation](https://doi.org/10.1080/01621459.1999.10473879));
the following corrections are specific to the coordinates and priors here.

Let `L` contain unique liabilities after zero-edge contraction and `h` the free
log gaps. The target density is expressed with respect to `dL dh`: Brownian
edge densities, the proper root prior if estimated, independent Normal log-gap
priors, and indicator constraints for observed categories.

- **Scale move:** draw a symmetric Normal increment `z` with SD
  `1/sqrt(max(1, d))`, where `d` is the number of free unique liabilities. Set
  each free `L' = exp(z)*L` and each free `h' = h+z`; leave any fixed root or
  cut unchanged. The log acceptance ratio is the joint log-density difference
  plus `d*z`. Log-gap translations have unit determinant. Evaluate observation
  constraints at the proposed point, including a fixed nonzero root's category.
  Reject invalid or unrepresentable proposals without clipping them.
- **Joint translation:** available only with an estimated root and free cuts.
  Translate every liability and every positive cut by `delta`, leaving the
  first cut at zero. Only the first gap changes: `g' = g+delta`. Draw `delta`
  from `Normal(root_mean-L_root, root_sd)`, restricted by `g'>0` and observed
  categories adjoining zero. Other observed intervals translate with their
  liabilities. The absolute root interval is invariant along this orbit, so
  the proposal ratio cancels the root prior ratio. The remaining log acceptance
  ratio is the first log-gap prior difference minus `log(g')-log(g)`. The latter
  is essential: a density in log-gap coordinates becomes a density divided by
  the gap in translation coordinates. All other gaps and Brownian increments
  remain unchanged.

Neither move adapts during sampling. Per-chain `scale_proposals`,
`scale_accepts`, `shift_proposals`, and `shift_accepts` count all sweeps,
including warmup. A high acceptance fraction alone does not establish efficient
mixing. Blocked checkpoints use `threshold-blocked-v1`; reference checkpoints
retain `threshold-gibbs-v1`. Resuming with a different sampler is rejected,
and move counters are validated along with the state, RNG, and draw checksums.

Correctness checks are separate from speed and calibration diagnostics:

- independent edge-Normal calculations and reverse transformations check the
  scale density ratio and its determinant;
- a controlled acceptance example detects omission of the translation's
  log-gap Jacobian, and an independently normalized proposal checks balance;
- a three-tip free-root/free-gap posterior matches independent two-dimensional
  quadrature after analytically integrating out terminal liabilities;
- independently generated joint-prior draws check stationary first and second
  moments after a joint step, including two free gaps;
- both samplers are checked against exact zero-edge half-Normal and truncated
  log-Normal cases, missing-data priors, and six stored R `mvtnorm` posterior
  references with matched fixed-cut/root conventions;
- support, fixed inputs, binary/ordered cases, serial/parallel agreement,
  checkpoint extension, sampler mismatch, and corrupted counters have
  regression tests. Default Gibbs draws still match the pre-refactor fixture.

#### Paired empirical comparison

The [comparison runner](compare_threshold_samplers.py) uses
[frozen inputs](fixtures/threshold_blocked_cases.json) from the completed
confirmation study. Selection was fixed before running the new sampler: two
primary fits with the largest original R-hat per scenario, plus the first
previously converged task by identity for each tree shape. These 16 datasets
include the original worst case, `threshold/ordered_sbc/28`. They are deliberately
selected stress tests, **not** an unbiased calibration sample or another
384-dataset confirmation. Each gets a new Gibbs and blocked fit, with distinct,
deterministic independent chain streams and matching priors and sweep counts.

A separate cohort contains 24 freshly generated, unselected 16-tip datasets,
cycling binary, ordered, and missing/internal/zero-edge prior-generative cases.
Its generator samples Gaussian edge innovations independently of the production
simulator. Four tree shapes and three branch-unit scales are represented. This
small cohort checks calibration behavior, with four independent-chain posterior
rank draws per dataset; its five rank bins have limited resolution. All complete
fits contribute coverage and ranks, regardless of mixing status.

Confirmation controls are four chains and 10,000 sweeps (2,000 warmup, thinning
4) per stress fit; fresh calibration uses 4,000 sweeps (1,000 warmup, thinning 2).
Quick mode reduces both the datasets and chain lengths for workflow checks.
The compact [comparison report](results-threshold-blocked.json) retains paired
convergence, effective samples per second, runtime, root/cut mean differences
relative to combined MCSE, and ancestral probability differences. Undefined
probability MCSEs remain counted. These are empirical diagnostics: comparing
two poorly mixed fits does not provide an exact correctness test, and neither
sampler resolves weak identification of an absent category.

Run locally from this branch and repository root:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.compare_threshold_samplers --mode confirmation --stage fit --jobs 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.compare_threshold_samplers --mode confirmation --stage score
```

The score stage reads saved fits without sampling. Task cache keys include the
inputs, independent seed, controls, numerical source hashes, and environment;
documentation edits do not invalidate fits. Full draws and task records remain
under ignored `cache-v1-threshold-blocked/`; only inputs and compact aggregate
results are tracked. Recorded timing includes fitting and summaries under
concurrent local task execution, not an isolated-host performance guarantee.

The fit stage writes a task manifest alongside the cache. Score-only replay reads
that manifest even after source changes, retaining the original fit provenance
and recording the scoring code separately. New experiments hash executable
Python syntax across the library and study sources, excluding docstrings and
comments; regression tests verify that text-only edits preserve cache identities
and executable changes invalidate them. Historical fits retain their recorded
source hashes rather than being silently relabeled as fits of the current code.

#### Completed comparison results

All 80 fits completed. On the 16 saved stress/control datasets, Gibbs passed
7/16 and blocked passed 13/16; on the 24 fresh datasets, the counts were 22/24
and 24/24. Every frozen input reproduced its original confirmation model
fingerprint (16/16), confirming tree, data, labels, and prior conventions.

The median parameter bulk-ESS/second ratio (blocked/Gibbs) was 3.892 in the
selected stress cohort, ranging from 0.292 to 82.177 across root/cut/log-gap
quantities. Median fitting-time ratio was 1.492. These summaries count parameter
quantities, including a gap and its logarithm, rather than independent datasets.
For the fresh cohort, median ESS/second ratio was 0.720 and median fitting-time
ratio 1.727. Binary examples generally do not benefit, and three stress cases
remain unconverged with joint moves. Keep Gibbs as the default; the additional
moves are useful for some difficult ordered problems, not uniformly faster.

The previously worst dataset had maximum R-hat/minimum bulk ESS of 1.086/53.7
in the new Gibbs fit versus 1.001/3342.6 with joint moves. This is a new paired
rerun, not a replacement or reclassification of the original confirmation fit.
Across all paired fits, root/cut mean differences were at most 3.701 combined
MCSE. Defined ancestral probability differences were at most 3.188 combined
MCSE. The report counts undefined probability MCSEs explicitly; differences
in unvisited probabilities cannot be standardized into a false precision claim.

For both samplers, root interval coverage in the fresh cohort was 24/24;
log-gap coverage was 15/16. Root rank counts were [2,6,4,7,5] for Gibbs and
[3,6,4,5,6] for blocked; log-gap counts were [3,5,5,0,3] and [3,3,2,5,3]. These
small, coarse diagnostics support agreement under matched targets but do not
establish universal calibration or identify an absent category from data.
The retained report includes normalized root/log-gap bias and RMSE.

The fit source hashes were frozen before the run. Subsequent scorer hardening
added manifest replay, undefined-fit handling, and AST-based hashing without
changing fitted draws or the production sampling code. The final score stage
reused the saved 80 fits and records its own source provenance separately.

Integration verification completed with **2,955 tests passed and six skipped**
in the full repository suite, with no failures. The two additional joint-prior/
checkpoint tests and three score-replay/provenance tests added after collection
also passed separately. All three canonical threshold notebooks were executed
without cell errors (7 simulation, 21 fitting, and 12 reconstruction code cells),
published to Markdown, and passed the Zensical build. Browser checks at widths
1365, 700, and 390 pixels found no uncontained tables or clipped figure labels;
the simulation/fitting/reconstruction pages retain 2/6/4 figures and references.

### Move ablation and expanded threshold confirmation

The next milestone separates three questions: whether each move preserves the
posterior, which fixed schedule is worth evaluating, and how that frozen choice
performs on new data. Gibbs remains the default, and the only public choices
remain `sampler="gibbs"` and `sampler="blocked"`. Private development schedules
turn scale and translation moves on independently; their checkpoint metadata
records the schedule, and incompatible resumptions are rejected.

#### Independent references with several estimated gaps

[`threshold_multigap_reference.py`](threshold_multigap_reference.py) constructs a
reference without the production simulator, likelihood, latent-state sampler, or
threshold helpers. On a star tree, conditional on root liability `r` and cuts
`c`, terminal liabilities are independent. An observed category `s` contributes

\[
\Phi\!\left((c_{s+1}-r)/\sqrt{t}\right)
-\Phi\!\left((c_s-r)/\sqrt{t}\right),
\]

where `t` is its branch duration and the outer bounds are infinite. A missing
observation contributes one. Multiplying these probabilities and integrating
against the independent Normal root/log-gap priors gives posterior moments.
A fixed root removes that integration dimension. Tensor Gauss–Hermite
quadrature is evaluated in bounded blocks, with reflected upper-tail
probabilities to avoid subtraction near one.

The three [stored targets](fixtures/threshold_multigap_quadrature.json) include
four categories with a free root, five categories with a fixed root, and five
categories with a free root and a missing tip. This exercises two or three free
log gaps and up to four integration dimensions. Orders 32, 48 and 64 agree;
maximum changes in posterior means between the final two resolutions are
`9.74e-11`, `3.46e-12`, and `1.07e-10`, respectively. These differences assess
numerical stability, not a certified quadrature error bound. An all-missing
case independently checks the known Normal and cumulative lognormal prior
moments.

All four schedules match these posterior means and second moments within six
measured Monte Carlo standard errors, with effective-sample and R-hat gates.
Squared draws have their own autocorrelation-based error estimates, so the
second-moment checks assess posterior spread as well as location. Frozen original blocked
draws remain bit-for-bit unchanged by the move separation. Each private schedule
also passes serial/parallel checkpoint-extension tests, including move counters
and rejection of a changed schedule. Regenerate the independent targets with:

```bash
OPENBLAS_NUM_THREADS=1 python -m validation.pcm_inference.generate_threshold_multigap_fixtures
```

#### Development selection and frozen evaluation design

The [design](threshold-move-study-plan.json) was recorded before fitting. The
[development report](results-threshold-moves-development.json) contains 128 fits:
four schedules on 16 earlier stress/control datasets plus 16 new multigap cases
with fixed/free roots and varied tree shapes. All fits completed. At the short
2,500-sweep budget, mixing passed in 4/32 Gibbs, 4/32 scale-only, 7/32
translation-only, and 9/32 both-move fits. These failures are retained.

The prespecified selection statistic gives each dataset equal weight: the
geometric mean of its minimum active-coordinate bulk ESS per fitting second,
relative to its paired Gibbs fit. It includes every complete fit regardless of
mixing status; an incomplete candidate disqualifies that schedule. Ratios were
1.398 for scale only, 1.893 for translation only, and **2.041 for both moves**.
The [frozen selection](threshold-move-selection.json) therefore retains the
existing two-move optional sampler, with no public algorithm or default change.
Its [frozen development evidence](threshold-move-selection-development.json)
retains the exact report used in that decision. The individual ratio range for
both moves was 0.330–64.731: this is not a uniform speed improvement.

Independent confirmation comprises 256 unselected datasets, each fitted with
Gibbs and the frozen candidate: 16/64 tips, four shapes, two through five
categories, fixed/free roots, and four observation scenarios. Branch units
cycle through 0.01, 1 and 100, with correspondingly transformed priors. Prior and
missing/zero-edge scenarios contribute calibration; fixed-truth rare/absent
scenarios contribute recovery diagnostics separately. Fixed parameters are
excluded from coverage and ranks. No datasets are redrawn to obtain preferred
category frequencies or mixing outcomes. Four independent-chain draws give
coarse ranks 0–4. All complete fits contribute, including mixing failures.

A separate long-chain phase revisits the three earlier blocked failures with
both original schedules. Each run saves a checkpoint and diagnostics at 10,000
sweeps, then extends to 40,000 sweeps. The original failures and intermediate
results remain inspectable. A scaling phase uses 256/1,024-tip balanced and
asymmetric trees, with three/five categories and short 1,000-sweep runs. These
measure computation and support, not large-tree posterior calibration. Scaling
workers restart per task so their peak resident memory is attributable to that
fit; peak memory from persistent development/confirmation workers is a
high-water mark and must not be interpreted as per-fit allocation.

[`threshold_move_study.py`](threshold_move_study.py) records task-level input,
seed, schedule, control, source and environment provenance. Numerical tasks are
cached individually; documentation edits do not invalidate them. Score-only
runs read saved manifests and never fit a model. Timing measures the actual
concurrent local workload. Component profiling is separate from fit timings,
and its nested cumulative times must not be added together.

```bash
# Development must finish and save its selection before confirmation is created.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_move_study --phase development --jobs 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_move_study --phase confirmation --jobs 5
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_move_study --phase long --jobs 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_move_study --phase scaling --jobs 2
python -m validation.pcm_inference.threshold_move_study --phase confirmation --stage score
python -m validation.pcm_inference.audit_threshold_moves validation/pcm_inference/cache-v1-threshold-moves/confirmation.manifest --output validation/pcm_inference/results-threshold-moves-confirmation-audit.json
```

The independent archive audit checks every saved observed-category interval,
fixed root, anchored/ordered cut, and ancestral category probability without
calling production threshold helpers. This verifies saved-draw support and
summary calculations; it does not turn a poorly mixed chain into a reliable
posterior sample. Large task archives and checkpoint stores remain untracked.
The remote-run branch/commit/sync instructions earlier in this roadmap still
apply; this milestone runs locally and requires no remote deployment.

#### Longer chains, profiling, and large-tree checks

All six [long-chain fits](results-threshold-moves-long.json) completed and passed
at 40,000 sweeps. Maximum R-hat across them was 1.00252 and minimum bulk ESS was
1,466.3. New blocked repeats already passed at the 10,000-sweep checkpoint;
Gibbs passed there for the binary case but failed for the absent and rare cases.
These use new independent seeds: they demonstrate run-to-run variability and
the value of additional sampling, not that extending the original blocked
chains necessarily caused their earlier failures to disappear. The original
80-fit report is unchanged. The [long-run audit](results-threshold-moves-long-audit.json)
verified 14,592,000 scalar observation constraints and exactly reproduced all
378 saved ancestral probability vectors.

All 16 [scaling fits](results-threshold-moves-scaling.json) completed, taking
9.1–42.4 seconds each under the local concurrent workload. Fresh-worker peak
resident memory, including Python and imports, ranged from 149.3 to 158.4 MiB.
The 1,024-tip cases completed in 14.4–42.4 seconds. **None passed the full mixing
rule at this 1,000-sweep budget.** The result supports computational feasibility
at these sizes, not a claim that 1,000 sweeps provide reliable large-tree
inference. The [scaling audit](results-threshold-moves-scaling-audit.json) checked
7,700,480 scalar observation constraints and exactly reproduced 10,224 ancestral
probability vectors. Every fixed root and cut ordering also passed.

The separate [component profile](results-threshold-moves-profile.json) used a
64-tip asymmetric, four-category case and 1,200 total sweeps. Scale and joint
translation consumed approximately 1.04 and 1.02 seconds within 8.05 cumulative
sweep seconds. Truncated-Normal sampling remains a substantial cost. Those
nested timings explain overhead; they are not independent terms to sum or a
portable hardware benchmark.

The [development audit](results-threshold-moves-development-audit.json) checked
23,584,000 scalar observation constraints and exactly reproduced all 5,288
saved ancestral probability vectors across all 128 fits, including mixing
failures. Full draw arrays remain in the ignored cache.

Execution note: an initial design-unit-test run instantiated the deterministic
held-out cases while checking only factorial counts, scenario labels, and
fixed-root metadata. It did not fit them or inspect category observations or
inference outcomes. The selection statistic was already prespecified; the
completed development report alone selected the candidate. The final design
test substitutes a metadata-only generator, and all held-out fitting started
after the selection was frozen. Thus no held-out outcome informed the choice.

The enhanced archive audits also independently recompute parameter means and
95% interval endpoints, including the quantities used by recovery scoring.
Across development, long-run and scaling archives, all 590 parameter summaries
passed; the largest mean discrepancy was `3.56e-15`. The audits record their own
source hash, NumPy version, task keys and draw checksums.


#### Completed independent confirmation

All **512 fits on 256 held-out datasets** completed. Gibbs passed mixing in
163/256 datasets and the frozen both-move candidate passed in 181/256. At 16 tips,
the counts were 120/128 and 125/128; at 64 tips, 43/128 and 56/128. The four-chain,
4,000-sweep budget is often insufficient at 64 tips. Maximum R-hat across the
complete study reached 1.1821; the report retains these failures.

The minimum-coordinate bulk-ESS/second ratio (candidate/Gibbs) had geometric
mean 1.0267, median 0.9649, and range 0.2274–30.7853. Median fitting-time ratio was
1.3301. Thus the development advantage does not imply a broad speed increase.
The existing two-move preset remains optional; Gibbs remains the default.
The [full report](results-threshold-moves-confirmation.json) stratifies results
by size, shape, category count, root treatment, observation scenario and branch
units. Its timings reflect the concurrent local workload.

Both samplers had identical aggregate 95% coverage counts in the prior-generated
cohorts: root 63/64; first/second/third log gaps 90/96, 62/64 and 28/32; prespecified
internal liability 91/96. These counts exclude fixed parameters and include
mixing failures. The third-gap estimate's binomial 95% interval is
71.0%–96.5%. Internal-liability coarse ranks were [14,16,17,33,16] for
Gibbs and [17,19,19,22,19] for both moves. The uneven Gibbs ranks remain part of
the evidence; neither interval coverage nor a passing mathematical reference
establishes that every finite chain has converged. Bias and RMSE are retained
separately for each quantity and scenario.

The fixed-truth absent-category stress condition used a generating gap of eight
in standardized units under the fitted log-gap prior Normal(-0.5, 0.7²), a much
more concentrated prior than the earlier study. Both samplers' first-gap 95%
intervals covered eight in **0/48** ordered datasets; second and third gaps also
had zero coverage. Rare-category first-gap coverage was 45/48, while later gaps
were less well recovered. These are deliberate fixed-truth prior-sensitivity
stress tests, separate from SBC. All observations are retained without filtering
for category occupancy. Extra sweeps can improve exploration but cannot remove prior sensitivity when
the data constrain a gap only weakly.

Defined paired parameter means differed by at most 3.216 combined MCSE; ancestral
probabilities differed by at most 4.197. Undefined indicator MCSEs are counted,
and the report saves indicator efficiency separately. Such pairwise agreement
is supplementary to independent target checks, especially when mixing fails.

The [confirmation archive audit](results-threshold-moves-confirmation-audit.json)
passed all 512 fits, 113,472,000 scalar observation constraints, 1,792 parameter
summaries and 15,104 ancestral probability vectors. Maximum mean discrepancy
was 1.42e-14; interval endpoints passed their numerical tolerance and category
probabilities agreed exactly. Across development, long, scaling and confirmation
phases, **662 fits** were completed and independently audited. All fitting source
hashes and the frozen selection remain unchanged; final scoring reused saved
fits and recorded its updated source provenance separately.

#### Integration verification

The full repository suite finished with **2,990 passed, six skipped and one
existing network-parser failure**. All threshold tests passed. The 37 focused
schedule, multi-gap moment, study and audit tests also passed, including six
cases added after full-suite collection. The stored quadrature fixture generator
reproduced its output byte-for-byte.

The network failure is `TestMajorTreeParser.test_single_admixture_edge`: the
expected gamma is 0.51, but the parser chooses 0.49. Restoring both threshold
production files to their pre-milestone copies in a separate package reproduced
the same outcome in 100/100 parses. The unchanged parser matches HEAD; its
length-only sort leaves equal-length hybrid labels dependent on input order.
Reversing that input pair changes the chosen gamma. Network code remains outside
this milestone's scope. The [integration record](results-threshold-moves-integration.json)
retains the failure, source hashes and baseline reproduction rather than claiming
an entirely passing suite.

The canonical fitting and ancestral-reconstruction notebooks executed all 21
and 12 code cells, respectively, without output errors. The final validation
prose is derived from the saved reports; it does not refit or select datasets.

The final Zensical build passed. Browser checks of the simulation, fitting and
reconstruction pages at 1365, 700 and 390 pixels found no uncontained tables,
page overflow, clipped figure labels or missing reference sections. The pages
retain their 2/6/4 figures. Ruff and whitespace checks also passed.

### Subtree schedules and bounded threshold runs

The next milestone targets dependence among liabilities on trees with internal
branches. The historical Gibbs sweep contains one randomly chosen nonroot
internal subtree translation. Translating every liability in a subtree leaves
all its internal edge differences unchanged: only the incoming branch and the
observed category bounds determine the conditional translation. Composing more
of these exact conditional updates preserves the same posterior, but costs
additional computation.

The [frozen experiment specification](threshold-subtree-study-plan.json) compares
that reference sweep with four uniformly selected subtree translations and with
one translation from each occupied log2 subtree-size bin. Schedules are selected
from geometry before sampling, never adapted to posterior draws. They remain
private research controls; the public Gibbs and blocked choices and their
historical seeded streams are preserved. The tracked
[12-case panel](fixtures/threshold_subtree_cases.json) contains eight selected
64-tip stress cases and four smaller/star controls from the previous study. It
is a development panel, not a random calibration cohort.

Independent 500-sweep pilots estimate kernel CPU cost before evaluating the new
fits. Candidate sweep counts approximate the CPU budget of 4,000 reference
sweeps in development and 8,000 in confirmation, with 20% burnin and no thinning.
The comparison uses effective samples per process CPU second to reduce the
influence of competing local jobs. Realized CPU ratios and wall times remain
available: the pilot budgets are approximate, not exactly equal elapsed times.

All **36 development fits completed**. Coordinate mixing passed in **5/12**
datasets under each schedule. Four translations improved the geometric mean of
minimum-coordinate bulk ESS per CPU second by **1.411 times**, and the size-bin
schedule by **1.246 times**. These aggregate gains did not satisfy the full
promotion rule: ancestral-indicator comparisons were undefined for four paired
datasets, and coordinate passing counts did not increase. The saved
[selection](threshold-subtree-selection.json) retains the historical schedule;
`indicator_ratio=null` means the all-dataset comparison is unavailable, not zero
measured efficiency. The most efficient development alternative, four uniform
updates, was frozen for a separate exploratory confirmation against Gibbs.

The development report identifies slow coordinates by root, cut, log gap,
internal liability, and tip liability. Across the reference fits, 296 internal
and 165 tip liability summaries failed their checks, compared with two root
summaries and nine log-gap summaries. These counts describe coordinates within
this selected panel, not independent datasets. Four translations reduced the
corresponding liability counts to 283 and 144. Coordinated movement helps some
coordinates, but this modest change does not eliminate slow exploration.

The [development archive audit](results-threshold-subtrees-development-audit.json)
checked **17,547,584 scalar observation constraints**, 99 parameter means and
intervals, and 1,422 ancestral probability vectors. All checks passed; probability
vectors agreed exactly and the largest parameter-mean discrepancy was below
`7.2e-15`. Analytic non-star targets independently check posterior means, second
moments, and cross-node products after conditioning a multivariate Gaussian on
one tip's category. These cases include fixed/free roots, a nonzero cut, missing
tips, and an exact zero edge. They exercise actual subtree updates, complementing
the existing star-tree multi-gap quadrature targets. Checkpoint and parallel
replay tests preserve every draw for both experimental schedules.

#### Bounded sampling controls

`fit_discrete_threshold_mcmc` and the reconstruction wrapper now accept
`max_steps`, `extension_steps`, and `max_probability_mcse`. A sweep cap requires
persistent storage. Diagnostics are evaluated first at `nsteps`, then after
bounded extensions of the same chains; burnin and thinning remain unchanged.
The final extension is clipped to the cap. Numerical failures stop immediately,
and reaching the cap without passing checks warns and returns the inspectable
result. Ordinary fixed-length calls retain their previous behavior.

`run_history` records each checkpoint from the current call, including coordinate
mixing, minimum effective sample sizes, maximum R-hat, and any requested
ancestral-probability check. `stopping_reason` distinguishes `diagnostics_passed`,
`max_steps_reached`, and `sampling_failed`. The optional probability target is in
probability units and checks ancestral category indicators, including the root,
using paired liability/cut draws. In addition to MCSE, indicators must meet the
existing R-hat/ESS rule. Unvisited categories have undefined precision and cannot
pass as if they were known zeros. Fixed/observed indicators are handled
separately. `converged` retains its original coordinate-based meaning, so a
bounded result can have converged=True while its probability target remains
unsatisfied. The repr and message expose the bounded stopping reason.

Tests compare clipped and nonaligned extensions with uninterrupted runs exactly,
including changed worker counts, resume from an earlier generation, and immutable
old result views. They check early stopping, numerical failure without retries,
invalid controls before storage creation, unvisited categories, and the
single-node root case. The fitting notebook executes a bounded extension of its
existing persistent example and explains how to inspect its stopping reason.

#### Reproducing and rescoring this milestone

From the repository root, use a Python environment containing this checkout:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_subtree_study --phase development --jobs 4
python -m validation.pcm_inference.threshold_subtree_study --phase development --stage score
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_subtree_study --phase confirmation --jobs 4
python -m validation.pcm_inference.threshold_subtree_study --phase confirmation --stage score
python -m validation.pcm_inference.audit_threshold_moves validation/pcm_inference/cache-v1-threshold-subtrees/development.manifest --output validation/pcm_inference/results-threshold-subtrees-development-audit.json
python -m validation.pcm_inference.audit_threshold_moves validation/pcm_inference/cache-v1-threshold-subtrees/confirmation.manifest --output validation/pcm_inference/results-threshold-subtrees-confirmation-audit.json
```

The ignored cache stores individual posterior archives, checksums, cases, seeds,
pilot timings, actual sweep counts, and source provenance. Score-only commands
reuse saved fits without resampling. The development selection is frozen before
confirmation observations are generated; confirmation uses 32 fresh datasets at
64/128 tips, spanning four shapes, two through five categories, fixed/free roots,
four observation scenarios, and rescaled branch units. This is a small balanced
panel across the listed factors, not their full factorial cross. Prior-generated
coverage/ranks are kept separate from fixed-truth rare/absent stress cases.

The numerical `_fit`, summary, probability, and reconstruction functions remained
unchanged during fitting. Concurrent fitter refinements affected only bounded-run
reporting, its repr, and inclusion of a single-node root in its optional monitor.
The [source audit](results-threshold-subtrees-source-audit.json) reconstructs the
recorded fitter AST from those explicit changes, matches both manifests, and
records hashes of the unchanged numerical functions. Scoring refinements allow
older archives without resource counters to report those counters as unavailable.
They do not alter their posterior draws or inference summaries.

All work in this milestone ran locally. Before a substantial remote repeat,
follow the branch/commit/push, execution, and return-sync instructions earlier in
this README; do not switch a live study's source checkout during fitting.

#### Completed subtree confirmation

All **64 fresh fits completed**. Gibbs passed coordinate mixing in **14/32**
datasets and the four-translation alternative in **15/32**. At 64 tips the counts
were **9/16 versus 9/16**; at 128 tips, **5/16 versus 6/16**. The alternative's
minimum-coordinate bulk ESS per CPU second ratio had geometric mean **0.9169**,
median **0.8675**, and range **0.2549–2.2126**. Its median realized CPU-time ratio
was **1.2931**: the pilots did not produce exactly matched final runtimes.
Efficiency is therefore normalized by measured fitting CPU time, with the
unmatched times retained rather than described as equal.

Among the 26 paired datasets with defined ancestral-indicator minima, the
geometric mean indicator ESS per CPU second ratio was **0.6503**. Undefined MCSE
counts were retained separately: 3,842 ancestral node/category indicators for
Gibbs and 3,931 for four translations. In development, the eight defined pairs
had indicator ratios **0.9800** for four translations and **0.8177** for the size
bins. Thus neither missing comparisons nor a coordinate-only gain establish a
probability-efficiency improvement. The experiments do **not** support promoting
a new public sampler or changing the default. Both additional schedules remain
private research controls.

The [confirmation report](results-threshold-subtrees-confirmation.json) retains
all failures, strata, calibration ranks, bias, and RMSE. The prior-generated
cohorts have only eight free-root cases and 12/8/4 cases for successive log gaps;
95% intervals cover 8/8 roots and 12/12, 8/8, and 3/4 gaps for both schedules.
These small counts do not establish general calibration. Fixed-truth absent
categories again expose prior sensitivity: all first-gap intervals miss the
extreme generating gap in 6/6 ordered cases under both schedules. Longer chains
cannot supply the information missing from those observations.

The [confirmation archive audit](results-threshold-subtrees-confirmation-audit.json)
passed **136,741,504 scalar observation constraints**, 224 parameter summaries,
and 4,576 ancestral probability vectors. Together, the two phases contain
**100 independently audited fits**, **154,289,088 observation constraints**, 323
parameter summaries, and 5,998 ancestral probability vectors. Saved probabilities
agree exactly with direct recounting of the archived paired draws.

Additional non-star quadrature tests marginalize an outside missing tip and
Gaussian tree root, leaving a clade-root prior with known mean and variance.
The independent star integral then supplies the clade/root and two estimated
gaps' posterior moments. This explicitly checks the interaction of subtree
translations with estimated thresholds. Orders 96 and 128 stabilize means within
`5.9e-10` and variances within `5.9e-9`; both schedules with fixed/free tree roots
match means and second moments within measured Monte Carlo uncertainty. Earlier
orders 48 and 72 were insufficient for the broader free-root marginal prior;
the reference resolution was increased before using it as an accuracy target.

The practical recommendation remains four independent chains, with the default
10,000 sweeps as a starting budget rather than a dataset-size guarantee. The
8,000-reference-sweep confirmation budget was frequently insufficient at 64 and
128 tips. Set an explicit extension cap appropriate to available computation,
inspect all diagnostics, and report unresolved checks if the cap is reached.
The executed notebook demonstrates this distinction: continuous-coordinate
checks pass at 8,000 sweeps, while ancestral indicator checks remain unsatisfied
at the 12,000-sweep cap even though the largest defined probability MCSE is about
0.010. A bounded controller manages sampling effort; it does not make a slowly
exploring posterior converge by declaration.

For a new replication, choose separate `--cache`, `--selection`, and `--output`
paths; the published selection is immutable. Unfinished manifests with changed
numerical/study source are rejected instead of silently mixing implementations.
Existing complete archives can always be rescored. Python source provenance
ignores formatting/docstrings for new manifests, and documentation-only changes
do not invalidate fits.

#### Integration and documentation verification

The full suite completed with **3,032 passed, six skipped, and the same existing
network-parser failure** (`test_single_admixture_edge`, gamma 0.49 versus 0.51).
No new full-suite failure was introduced. All **44 new focused checks** passed
across their runs: 21 bounded-execution cases, 17 subtree cases, and six study
safeguards. Eight were added after full-suite collection and passed separately.
The existing multi-gap targets and execution/archive regressions also passed.

The fitting and reconstruction notebooks executed all **23 and 12 code cells**,
respectively, without errors. The fitting example's budget warning is intentional
and explained beside its output. Both Markdown pages were regenerated from saved
outputs. An isolated Zensical build passed; the shared build directory was in use
by the running preview. Missing generated preview artifacts from the competing
build attempt were restored without replacing files produced by that preview.
Browser checks at **1365, 700, and 390 pixels** found no page overflow, uncontained
tables, clipped drawing labels, or missing reference sections. Desktop and phone
screenshots were inspected, including the new horizontally scrollable diagnostic
table. The [integration record](results-threshold-subtrees-integration.json)
retains these results. Scientific summaries added after execution contain no new
code cells or changed numerical examples.


## Conditional ancestral probabilities and terminal-marginalized prototype

The public reconstruction and optional bounded probability monitor now default
to `probability_method="conditional"`. This Rao–Blackwell estimator averages
conditional Normal interval probabilities using each draw's own thresholds and
neighboring liabilities. `probability_method="indicator"` retains category counts
for exact reproduction of the earlier estimator. Neither option changes the
posterior sampling stream. Diagnostics record the estimator and calculate its
own R-hat/ESS/MCSE. Observations and mathematically constant expectations have
zero MCSE; a numerically constant sequence without that justification remains
unassessed. An exactly known probability of 0.5 does not mean a certain category.

Implementation checks compare the conditional means/variances with an independently
assembled dense precision matrix, and interval masses with independently scaled
numerical integration, including adjacent floating-point endpoints and 38–40 SD
tails. Empty intervals remain impossible. Tests cover missing observations,
observed internal/zero-edge groups, fixed roots with estimated cuts, persistent
arrays, bounded monitoring, and unchanged public seeded sampling streams.

### Repeated estimator check

`threshold_probability_study.py` runs 24 prespecified independent fits of a
three-category star with fixed cuts and a proper Gaussian root prior. Scalar
quadrature independently supplies its root-category probabilities:
0.56821023, 0.41230975, and 0.01948002. All 24 fits completed and passed the
coordinate diagnostics. Each fit has four chains, 1500 sweeps and 300 warmup
sweeps. Both estimators use the same draws. The stored report is
[`results-threshold-probability-estimators.json`](results-threshold-probability-estimators.json).

| Root category | Indicator RMSE | Conditional RMSE | Conditional empirical SD | RMS reported conditional MCSE |
| --- | ---: | ---: | ---: | ---: |
| 0 | 0.006881 | 0.003833 | 0.003716 | 0.003959 |
| 1 | 0.006893 | 0.003580 | 0.003475 | 0.003653 |
| 2 | 0.002241 | 0.000338 | 0.000331 | 0.000364 |

All conditional estimation errors are within 2.13 reported MCSEs of the
independent target; no MCSE is undefined in this experiment. This supports the
estimator and its error accounting on this model. It does not promise a universal
variance reduction for correlated chains or establish calibration on all trees.
The saved task records retain bias, every replicate and its source provenance.

### Collapsed prototype: target and decision

The private `_collapsed_terminal=True` model override uses a distinct versioned
kernel (`terminal-slice-v1`). After exact zero-edge contraction it integrates
nonroot terminal groups, leaving Gaussian edge densities on the retained tree,
the root/log-gap priors, retained observation constraints, and Normal interval
masses for observed terminals. Missing terminal observations contribute one.
A tip that shares an internal group is retained. Internal liabilities and gaps
are updated on this marginal target with finite-budget stepping-out slice
sampling; unconstrained Gaussian conditionals are drawn directly. Terminal
liabilities are regenerated last, and are never used to constrain the next
collapsed update. This derivation avoids invalid partially collapsed Gibbs
update orderings. Public `sampler` choices and their seeded trajectories remain
unchanged; the prototype cannot be mixed with the experimental joint/subtree
schedules. Checkpoints record the private kernel version and reject mismatches.

Independent tests integrate the original joint density to recover the collapsed
density, and compare means, second moments and cross-node moments with selected
Gaussian and multigap quadrature targets. All **13** targeted collapsed posterior
checks passed, including stored R Gaussian-rectangle ancestral probabilities,
fixed/free roots, missing data, and exact zero branches. These R fixtures establish
agreement under matched assumptions; they are not an R runtime comparison.

The frozen development study uses all 12 difficult/control cases from the earlier
subtree panel and both kernels: **24 complete fits**. Independent pilot timings
allocate approximately equal CPU budgets, with actual CPU and wall time retained.
Every saved observation constraint was checked (**9,244,992 scalar checks**).
The study compares both estimators on identical saved draws, and uses MCSE squared
times CPU cost for probability efficiency rather than comparing raw ESS between
different estimators.

- Gibbs passed coordinate checks on **5/12** cases; collapsed passed **3/12**.
- The collapsed/reference geometric mean minimum-coordinate ESS per CPU second
  was **0.1592**. Some star controls benefited; the difficult cases did not.
- Conditional-probability MCSE was undefined for **110** ancestral components
  with Gibbs and **133** with the prototype. The overall probability-efficiency
  ratio is undefined, rather than replacing missing comparisons by zeros. Some
  controls have only analytically fixed ancestral probabilities and hence no
  stochastic probability-efficiency comparison.
- The frozen promotion gate failed. The public default remains Gibbs and no
  64/128/256-tip confirmation cohort was launched. Ratios from poorly mixed
  chains are descriptive, not evidence of accurately estimated probabilities.

See [`results-threshold-collapsed-development.json`](results-threshold-collapsed-development.json).
The prototype is useful as a checked research implementation, but this local
slice strategy does not justify public exposure or a larger study.

### Reproduction and stored evidence

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_probability_study --jobs 3
python -m validation.pcm_inference.threshold_probability_study --stage score

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_collapsed_study --stage fit --jobs 3
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m validation.pcm_inference.threshold_collapsed_study --stage score --jobs 3
```

The collapsed manifest freezes the observed cases, independent streams, pilot
budgets, source hashes and selection rule before production fits. Its fit and
score source hashes agree. Collapsed-study scoring reads the saved NPZ draws and never invokes
the fitter; it checks checksums, model support and observation constraints.
An additional independent star-tree precision calculation reproduced all **144**
category summaries and scalar MCSEs from the 24-repeat archives, checking
**345,600** observation constraints. Maximum mean and MCSE differences were
2.11e-15 and 3.47e-18; see
[`results-threshold-probability-audit.json`](results-threshold-probability-audit.json)
and `python -m validation.pcm_inference.audit_threshold_probabilities`.

Fits and bulky draws remain in ignored `cache-v1-threshold-collapsed` and
`cache-v1-threshold-probability`; compact reports are tracked. Documentation-only
changes do not invalidate numerical source hashes. Use a new `--cache` path for
an independent replication. The remote-run protocol earlier in this file still
applies before any substantial remote execution; these studies ran locally.

Method references: [Neal, Slice Sampling](https://arxiv.org/abs/physics/0009028)
and [Robert and Roberts, Rao–Blackwellization in the MCMC era](https://arxiv.org/abs/2101.01011).

Final integration: **3,078 passed, six skipped, no failures** in 44:34.
The earlier unrelated network-parser failure did not recur in this run; this
work did not modify network code. All 27 new core/study checks and 13 collapsed
posterior-target checks passed; three study-scoring tests were added after
full-suite collection and passed separately. The 78 reconstruction, bounded-run
and execution checks also pass. Both canonical notebooks executed without
errors (23 fitting and 13 reconstruction code cells), were published, and pass
the isolated Zensical build. Browser checks at 1365, 700 and 390 pixels found
no page overflow, uncontained tables or clipped SVG labels. The saved-estimator
score-only stage reproduces its report byte-for-byte. Lint and whitespace
checks pass. See
[`results-threshold-conditional-integration.json`](results-threshold-conditional-integration.json).


## Fixed-threshold liability pruning

A private deterministic pruning engine now integrates Brownian liabilities at
fixed cutpoints. It preserves the existing root, category-order, missing-data,
and zero-edge contracts and separates grid-resolution checks from finite-domain
checks. It is not a new public fitter or a replacement for free-threshold MCMC.

See the [development report](README-threshold-pruning.md) for the independent
Gaussian and R targets, frozen-case refinement, larger-tree benchmarks,
numerical limitations, and reproducible evaluate/score commands. The executed
[research notebook](threshold-pruning.ipynb) introduces the calculation with a
tree/trait drawing and ancestral liability density plots.


## Adaptive fixed-threshold liability integration

The private integration engine now refines local Gaussian quadrature panels
and finite domains separately, uses banded transitions, and reports explicit
time, point, memory-work, and refinement exhaustion. The confirmation study
passes 49/50 cases: all six stored R references, all 12 frozen cases, 19/20
scaling cases through 1,024 tips, and all 12 held-out cases. The 1,024-tip
asymmetric case reaches its 300-second budget and remains unresolved.
An independent scalar audit passes all 13 star-tree likelihood, moment, and
category-probability targets.

See the [adaptive report](README-threshold-adaptive.md),
[compact results](results-threshold-adaptive-confirmation.json), and updated
[executed research notebook](threshold-pruning.ipynb). This milestone remains
private and conditions on supplied cutpoints; estimated-threshold inference
and a public pruning interface require further work.


## Accuracy across changing threshold cutpoints

A new prespecified panel checks 363 likelihoods and 352 adjacent proposal
ratios against independent scalar Gaussian integration. All pass, including
78 pairs with changed final grids and gaps down to 1e-14. The work fixes
loss of interval width when centering tiny observed categories on their
parent liability. Four before-fix regression cases now pass.

See the [changing-cutpoint report](README-threshold-cutpoints.md) and expanded
[research notebook](threshold-pruning.ipynb). The study remains private and
does not introduce an estimated-threshold sampler or public fitting option.

## Posterior sampling with integrated liabilities

A private Metropolis prototype now estimates log threshold gaps while the adaptive
pruning engine integrates Brownian liabilities. It averages conditional ancestral
probabilities over threshold draws and includes both within-threshold and
between-threshold liability variance. An unresolved inner integral stops the
chain; an exact likelihood upper bound can prove some proposal rejections before
integration. No public sampler option or optional dependency has been added.

The staged study checks one-gap and then two-gap posteriors against independent
integrals, repeats the comparisons with tighter tolerances, and measures cost
and probability precision against Gibbs and blocked sampling. See the
[development report](README-threshold-pruning-posterior.md) and
[research notebook](threshold-pruning-posterior.ipynb) for outcomes, interpretation,
and reproducible fit/score commands. Public adoption and large-tree readiness
remain separate decisions based on those results.


## Refinement of unlikely threshold proposals

The private adaptive integrator now widens its liability domain and Gaussian
transition band when a failing tail check accompanies an exhausted quadrature
order. Ordinary refinement paths are retained, and success still requires two
independently resolved domains. Unresolved calculations continue to stop chains.

Both proposals that stopped the original balanced-tree sampler now resolve
within the original per-integral limits. Repeated studies pass all 320 posterior
functional comparisons, 363 changing-cutpoint likelihood checks, and 352 adjacent
likelihood-ratio checks. The 50-case fixed-threshold panel retains its previous
49 passes, identical likelihoods and refinement paths, and the unresolved
1,024-tip asymmetric resource limit. All 124 focused tests pass.

See the [refinement report](README-threshold-tail-refinement.md) for the bounded
fallback, the rejected early-expansion experiment, independent references, and
the repeated sampling benchmark under unchanged budgets. The updated
[posterior notebook](threshold-pruning-posterior.ipynb) visualizes the original
observations and shows the refinement attempts for a previously stopped proposal.
This remains private development; no public fitter option or dependency changes.


## Observation bounds for threshold proposals

The private pruning sampler now screens proposals using conservative bounds on
individual observed-category probabilities. A minimum over marginal bounds is
valid for correlated observations. The shortcut uses the original Metropolis
random draw, preserves exact zero-support handling, and leaves unresolved
integrals as explicit failures. Stops now retain the proposed/current gaps,
acceptance comparison, and numerical attempts for offline inspection.

All 144 focused tests and 320 posterior functional comparisons pass. The ten
reference pruning runs retain identical saved trajectories while avoiding about
17–22% of quadrature evaluations (19.64% in aggregate for ordinary controls).
Both captured later benchmark proposals can be rejected by the new bound.
The unchanged runtime benchmark still has two incomplete pruning fits, now at
per-chain time limits; these failures remain visible. No public option or
dependency is added.

See the [observation-bound report](README-threshold-observation-bounds.md),
[work comparison](results-threshold-observation-bound-comparison.json), and
[updated research notebook](threshold-pruning-posterior.ipynb). The full benchmark
and independent reference checks remain distinct from a claim of public or
large-dataset readiness.


## Optional Pyro NUTS prototype and reusable Bayesian runner

The private [Pyro NUTS milestone](README-pyro-nuts.md) separates a model-independent
execution layer from the threshold density and reconstruction adapter. The
runner accepts named unconstrained parameter blocks, a differentiable potential,
and an independent initializer; the executed
[development notebook](pyro-nuts-prototype.ipynb) demonstrates both a threshold
model and Gaussian regression through that interface. Pyro and CPU PyTorch were
installed only in an isolated environment; public methods and required
package dependencies are unchanged.

All 79 focused checks pass, including dense Gaussian densities, Jacobians,
automatic derivatives, truncated-gap references, existing R diagnostic fixtures,
RNG isolation, optional imports and partial-chain retention. All 15 posterior
reference fits pass, with 240/240 functional checks (80/80 for NUTS).
Both 16-tip NUTS benchmark fits complete without divergences, but the asymmetric
fit flags internal-liability mixing. NUTS is slower than Gibbs in these tests,
so the prototype remains private and Gibbs remains the default. A future
coordinate/operation optimization experiment can use these preserved results.

The [reference](results-pyro-nuts-reference.json),
[benchmark](results-pyro-nuts-benchmark.json), and
[integration](results-pyro-nuts-integration.json) records preserve diagnostics,
runtime, memory, source provenance and all planned outcomes. The study runner
`pyro_nuts_study.py` separates fitting from scoring; both reports reproduce
byte-for-byte from saved fits in an environment without either optional backend
package. Bulky caches remain ignored.
