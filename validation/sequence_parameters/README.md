# Likelihood evaluation and selected parameter fitting

This record covers the dependency-free pruning optimization and optional K80/HKY85
parameter estimation in `fit_sequence_tree`. It does not add topology search,
rate mixtures, indel models, confidence intervals, or parameter fitting for other
model families. Existing calls still fit branch lengths alone and return a ToyTree.

## Numerical design

The likelihood evaluator batches spectral transition calculations for unique edge
lengths and reuses contiguous partial-likelihood, scaling and gradient buffers.
Leaf indicators are stored once in the partials buffer, without copying them on
every evaluation.
Only gradient calls allocate contribution storage. Transitions are rebuilt from
the current model on every evaluation; no old model transitions survive a model
change. Original-order site output owns its data. The pre-change implementation
is frozen in `reference_sequence_tree.py` solely for differential checks.

Joint fitting uses observable unrooted split sums, log kappa, and three frequency
logits. The frequency transform reserves `min_frequency` mass for each base and
softmax distributes the remainder. The fourth logit is fixed to zero. The mean
substitution rate remains normalized to one, so lengths retain their original
units. Unselected parameters remain fixed; empirical frequencies are not silently
substituted for estimated frequencies. Starting values are not clipped.

Analytic branch gradients and numerical model gradients drive optimization.
Feasible finite differences at a separate step and local perturbations check
candidate solutions. The supplied and neutral model starts are tried (identical
starts are deduplicated), and the best verified fit is returned. Failed starts
are recorded and warn if another start succeeds. Model/edge boundary and local
flatness flags describe numerical limitations, not confidence intervals. These
local checks and two starts do not establish a global maximum.

## Independent references

`generate_references.py` saves a reproducible 2,000-site alignment and runs
`reference.R`. References use phangorn 2.12.1 and ape 5.8.1 (the exact recorded
versions are in `references.json`). Four optimizations match K80 kappa, HKY85 kappa
with fixed unequal frequencies, HKY85 frequencies with fixed kappa, and joint
HKY85 fitting. All optimize lengths on the same fixed unrooted topology.

It is essential to set phangorn's `statefreq="estimated"`: its default uses
empirical frequencies when `optBf=TRUE`, which answers a different question.
ToyTree and phangorn agree within 2e-5 in total log likelihood, 0.003 in kappa,
0.0002 in frequencies, and 0.0004 in named tip-to-tip distances. These are
independent regression tolerances, not statistical precision claims. Ordinary
tests read saved fixtures and do not require R.

Differential tests cover all six fixed models, both ambiguity policies, zero and
positive lengths, serial unary edges, and reuse of the evaluation context.
Existing brute-force ancestral-state sums, branch-gradient checks, rooting
invariance tests, and previous fixed-parameter phangorn fixtures remain in use.
Additional tests cover selected/fixed parameters, validation, bounded estimates,
root-stem preservation, split allocations, small trees, multifurcations,
impossible zero-length starts, optimizer failure, default compatibility and
unchanged seeded distance-bootstrap trees through the combined workflow.

## Simulation study

`study.py` uses three seeds, 500 and 5,000 sites, and both K80 and HKY85 with
kappa 4. HKY85 generating frequencies are (0.35, 0.15, 0.20, 0.30). Starts use
kappa 1.5 and, for HKY85, equal frequencies. All 12 fits passed independent
verification. `study.json` records estimates, likelihood gains, timings, warnings
and evaluation counts. Estimates vary among realizations; the study is a small
numerical/recovery check, not a general assessment of statistical reliability.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 python validation/sequence_parameters/generate_references.py
OPENBLAS_NUM_THREADS=1 python validation/sequence_parameters/study.py
OPENBLAS_NUM_THREADS=1 python validation/sequence_parameters/benchmark.py
OPENBLAS_NUM_THREADS=1 python validation/sequence_parameters/final_memory_check.py
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer/test_sequence_parameters.py tests/infer/test_sequence_tree.py
```

`benchmark.py --resume` completes only missing records after an interrupted run.
It benchmarks the frozen reference and initial optimized implementations on the
same inputs and
runs every repetition in a fresh process. It warms up once, measures three
repetitions, restricts OpenBLAS to one thread, and applies a five-minute limit
per process. The 30/100-taxon trees have height 0.3 under HKY85; 500/5,000-site
alignments either vary normally or repeat 50 simulated columns. Each record
contains ten-evaluation kernel timings, complete checked branch-fit runtime,
fitted likelihood and peak process RSS. RSS includes imports and retained input/
context data, not just the fitter. `environment.json` records software versions.
The workstation is shared with documentation and test work, so these timings
are development measurements rather than dedicated-machine speed guarantees.

## Measured performance

The full grid compares the previous evaluator with the initial optimized kernel
(frozen in `initial_optimized_sequence_tree.py`). A redundant leaf buffer was
removed afterward; a separate fresh-fit memory check measures the final code.

| Taxa | Sites | Pattern source | Previous fit (s) | Initial optimized fit (s) | Runtime reduction | Previous/initial RSS (MiB) |
|---:|---:|:---|---:|---:|---:|---:|
| 30 | 500 | repeated | 1.168 | 0.609 | 47.9% | 94.4 / 94.7 |
| 30 | 500 | varied | 1.582 | 1.032 | 34.8% | 97.0 / 99.5 |
| 30 | 5000 | repeated | 1.209 | 0.669 | 44.7% | 95.0 / 95.3 |
| 30 | 5000 | varied | 7.743 | 5.786 | 25.3% | 125.2 / 149.0 |
| 100 | 500 | repeated | 15.428 | 9.106 | 41.0% | 97.4 / 98.2 |
| 100 | 500 | varied | 16.313 | 9.708 | 40.5% | 107.6 / 116.0 |
| 100 | 5000 | repeated | 15.915 | 8.586 | 46.1% | 98.8 / 98.8 |
| 100 | 5000 | varied | 70.139 | 51.436 | 26.7% | 209.6 / 296.9 |

Times are medians of three complete fits, including convergence and independent
verification. No numerical tolerances were relaxed for speed. See raw records
for per-repetition likelihoods and kernel timings. The recorded repeated-pattern
and varied-pattern cases bracket distinct workloads rather than providing a
general runtime predictor. Pattern compression makes alignment length alone
an incomplete measure of cost.

The next performance target is the gradient/outside traversal and repeated
evaluations during joint parameter fitting. Numerical model gradients require
additional pruning evaluations. Analytic model derivatives would need independent
verification before replacing them; model complexity or topology search should
not be added merely to hide this cost. No compiled dependency is required here.

### Final memory investigation

The initial full grid retains a kernel-testing context while constructing
another context for fitting. Reusable scratch buffers made that harness
retain considerably more memory. Final code also removes a redundant copy
of leaf indicators and their per-evaluation copies. The fresh-fit check
does not retain an extra evaluator and uses 100 taxa and 5,000 varied sites.

After one warm-up, three final-code fits have a median of **50.302 s**
and median peak RSS **197.6 MiB**. The separate reference memory check
measured **67.740 s** and **193.5 MiB**.
This additional reference measurement is one run, not a three-run median;
the table above contains the repeated reference timings. All final likelihoods
equal the reference result. The final result retains the speed target without
the large apparent RSS regression from retaining two evaluators.

Raw values and reproduction are in `final_memory_check.jsonl`,
`final_memory_check.py`, and `fit_memory.py`. All benchmark cases completed
within their five-minute per-process limits. No fitted likelihood changed
in any recorded comparison.

## Regression and documentation status

The full inference, core, distance, modification and random-tree regression run
reports **1,719 passed, one skipped, and two failed**. It includes all 30 new tests.
Both failures were previously recorded and are unrelated: `test_node_height` and
`test_public_docs_have_scoped_statuses_without_selector_claims`. The latter
expects the phrase "Compatibility only" in the time-tree overview. Neither is
changed here. Seeded bootstrap comparisons use identical distance settings and
produce identical replicate trees.

After the leaf-buffer cleanup, all 729 inference tests pass (one skipped);
all 107 focused likelihood/workflow tests pass.

The sequence-tree and workflow notebooks are executed and saved, their pages
are republished, and the documentation builds. The new three-panel example,
parameter table and prose were checked at desktop and narrow widths. Public
model fitting remains optional, and distance bootstrap replicates are not
substitution-parameter fits.
