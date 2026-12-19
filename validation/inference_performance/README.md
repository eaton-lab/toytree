# Inference performance and compatibility

This record covers the allocation and preparation changes made on 2026-10-09.
Public signatures, defaults, dependencies, and scientific models are unchanged.
The targets are balanced workloads with 100–500 taxa, long alignments, and
repeated serial bootstrap inference. Larger matrices are scaling checks.

## Reproduction

Use the same Python environment for both implementations:

```bash
OPENBLAS_NUM_THREADS=1 python validation/inference_performance/benchmark.py \
    --output validation/inference_performance/results.json
python validation/inference_performance/summarize.py
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer/test_inference_performance.py -q
```

The benchmark resumes existing records; use a new output file for a fresh run.
`--stages` selects named stages. Each repetition launches a fresh process with
OpenBLAS, MKL, and OpenMP restricted to one thread and a five-minute wall-clock
limit. There are three measured repetitions per implementation and case. Small
NJ and analytical-distance calls warm imports and numerical libraries before
timing; these are not full-size warmups of every solver. Elapsed measurements
exclude input construction and imports. Peak resident memory includes them,
including construction of the source tree's distance matrix. Peak memory is
therefore a whole-process measurement, not an estimate of kernel allocations.

[Raw measurements](results.json), [median tables](measurements.md), and
[host/thread settings](environment.json) provide the reproducible record.
[Source hashes](implementation-hashes.json) identify the measured kernels and
frozen reference files.
Python, NumPy, and SciPy versions are recorded per successful repetition.
Timeouts and failures are retained rather than replaced by extrapolated times.
Absolute times depend on hardware and system load. The regression suite briefly
ran during some distance/fitting measurements; the three individual repetitions
remain available for assessing that variability.

Joining and fitting use exact distances from a seeded unit-height random tree
(rescaled to height 0.1), or an explicitly unbalanced comb tree. Sequence
workloads use a shared random ancestor with an independent 5% cyclic-base
change probability per observation (seed 41), without missing data. Bootstrap
uses seed 17. This creates reproducible finite-distance computational workloads;
it is not a biological recovery study or a claim that JC69 generated the data.
The tutorials retain their separate model-based simulation examples.

The `reference/` directory freezes the pre-optimization implementations.
`baseline.py` binds their joining, distances, fitting, diagnostics, bootstrap,
and workflow components together without replacing production imports. Shared
unchanged tree/model/validation infrastructure remains in the installed source.
These copies are test and benchmark references, not a second supported API.
Fixed-topology likelihood fitting deliberately uses the same unchanged production
implementation in both benchmark arms: differences there reflect run variability,
not a fitter optimization.

## Measured results

For 100 taxa, 2,000 sites, and 100 JC69/BIONJ bootstrap replicates, median
runtime fell from **20.63 s to 7.15 s (65% lower)**. Both implementations
returned 100 successful replicates in every repetition. This exceeds the 20%
bootstrap runtime target on this representative workload. At 300 taxa with
the same sites and replicate count, the median changed from **184.73 s to
65.92 s (64% lower)**. All replicates again succeeded. Process peak memory
was essentially unchanged for these bootstrap runs.

The complete 100-taxon workflow, including primary inference, distance fitting,
diagnostics, and 100 bootstrap replicates, changed from **22.92 s to 9.28 s
(59% lower)**. All six runs have the same primary topology identifier, total
length, RMSE, bootstrap topology digest, negative-edge count, and success count.
At 300 taxa, the full workflow changed from **186.41 s to 67.98 s (64% lower)**,
again with matching numerical summaries and the complete bootstrap topology digest.

The smaller likelihood-distance bootstrap (15 taxa, 500 sites, ten replicates)
changed from 1.74 s to 1.68 s, a modest 4% difference. Preparation reuse does
not remove the numerical likelihood optimization cost.

At 1,000 taxa, BIONJ fell from 7.36 s to 4.31 s and UPGMA from 2.69 s to
1.72 s. NJ improved more modestly, from 5.09 s to 4.39 s. Analytical JC69
distances for 500 taxa and 10,000 sites fell from 13.28 s to 3.92 s. These
are measurements of this input family, not speed guarantees for every model
or missing-data pattern.

The **20% whole-process joining-memory target was not met**. At 1,000 taxa,
BIONJ peak RSS changed from 189.5 to 184.7 MiB (about 2.5% lower); NJ and
UPGMA changed less. Imports, source-distance construction, and the retained
dense input contribute to the process peak. Reduced temporary allocations
do not by themselves establish a comparable decrease in process RSS.

## Changes and compatibility

- NJ, BIONJ, and UPGMA reuse owned distance storage. Active cluster order remains
  explicit; joining scores are examined in bounded blocks. Only BIONJ allocates
  variance storage. NJ's upper-triangle and BIONJ's lower-triangle traversal,
  tie tolerance, reduction order, and cluster ordering remain unchanged.
- Bootstrap prepares encoded observations once and selects the same ordered
  columns for every seeded draw. Observation masks and fixed likelihood model
  templates are reused. Empirical frequencies are still estimated separately
  within each replicate. No multiplicity weighting or pattern compression was
  introduced into bootstrap counting.
- Canonical sequence counting avoids unnecessary masked copies and repeated
  comparisons. Fractional observations retain their ordered accumulation.
  Transition and transversion divisions remain separate: combining them changed
  rounding enough to alter tiny negative-edge warnings during development, so
  that shortcut was rejected.
- Signed diagnostic paths are accumulated bottom-up and filled at each pair's
  common ancestor. Root stems remain excluded. The combined workflow reuses a
  validated matrix snapshot. Tree-only distance fitting omits report tables,
  while retaining convergence, optimality, finite-path, and negative-edge checks.

The differential suite covers ties across score blocks, additive and unbalanced
inputs, all-zero matrices, duplicated observations, signed paths, extreme scales,
all analytical and likelihood models, observation policies, empirical/supplied
frequencies, seeded failures, and full workflow support. Existing independent
ape fixtures, graph path checks, constrained-fit optimality checks, and support
count tests remain in the inference suite.

## Regression result

The complete regression command was:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer tests/distance tests/core \
    tests/mod/test_root_unroot.py tests/mod/test_rooting_hardening.py \
    tests/pcm/test_sim_discrete.py tests/pcm/test_sim_discrete_analytic.py -q
```

The inference, distance, core (including alignment), rooting, and sequence
simulation regression run completed with **1,089 passed, one skipped, and one
unrelated existing failure**. The failure is
`tests/core/test_node_class.py::TestToyTreeNodeMethods::test_node_height`, which
assigns a child above its parent and is rejected by the existing height validator.
The skipped alien-tree suite is an unfinished method, not an optimized estimator.
Two expected deprecated-parsimony warnings were emitted.

## Interpretation and next stage

These changes retain exact joining rather than approximating neighbor search.
Dense distance storage remains quadratic, joining remains cubic, and serial
bootstrap cost still grows with the number of replicates. Preparing an alignment
once does not make long alignments out-of-core. Fixed-topology fitting retains
its sparse pair-by-split matrix, which can be large for unbalanced trees.

The next scientific stage should remain fixed-topology substitution-parameter
estimation, with explicit identifiability, convergence, and derivative checks.
Profile its repeated pruning and transition-matrix calculations before choosing
an acceleration backend. A focused Numba prototype is a reasonable experiment
for array loops; Cython or Rust with distributed binary wheels are alternatives
for a stable production kernel. No compiled dependency is added in this pass.

The 500-tip comb-tree fitting case fails in the preexisting `ToyTree.copy()`
implementation (`deepcopy` exceeds Python's default recursion limit). This is
independently reproducible by copying `toytree.rtree.imbtree(500)` without fitting.
After the first observed failure, that benchmark case checks copyability before
solving, so remaining repetitions report the same limitation promptly. No global
recursion-limit change or different copying semantics were introduced. Iterative
deep-tree copying needs a separate hardening pass before claiming support for
this extreme shape in methods that return copied trees. The
balanced 500-tip case and diagnostic-only comb-tree case are measured separately.

A warmed [fixed-topology likelihood profile](likelihood-profile.txt), reproduced
with `profile_likelihood.py`, uses 30 taxa and 500 sites. It records 320 likelihood
evaluations; pruning evaluation accounts for about 96% of profiled cumulative
runtime. Transition-matrix construction and normalization are substantial parts
of that evaluation. The optimizer's reported 125 evaluations exclude additional
checks; this distinction matters when planning parameter estimation. Retain the
independent finite-difference and boundary checks rather than removing them to
claim a speedup. Profile times include instrumentation overhead and are separate
from the fresh-process timing grid.

Both updated tutorials were executed and saved, and the documentation build
succeeded. Figures, support labels, warning outputs, and links were inspected at
1,280-pixel desktop and 640-pixel narrow widths. The workflow still reports RMSE
0.001009 and 100 successful resamples; the bootstrap example retains support
0.53 and the sparse-data example records 94 successes and six failures.

## Rechecks and limits

The grid contains 312 records: 306 completed measurements and six failed
repetitions of the same unsupported 500-tip comb-tree copy. No repetition
exceeded the five-minute limit. Initial timings affected by the polytomy update
are retained in [the archived measurements](initial-affected-measurements.json);
`results.json` contains their fresh-process replacements.

The only median runtime regression above 10% in the grid was the 30-tip balanced
fit (0.270 s versus 0.302 s). A [warmed, alternating recheck](small-fit-recheck.json)
with ten calls per implementation gave 0.00849 s versus 0.00506 s. This is
consistent with first-call/system variability rather than a steady-state fitting
regression. It does not erase the original measurements. Reproduce it with
`recheck_small_fit.py` after the main timing run.

A separate probe caught excess Python overhead when assigning many tiny child
pairs at broad polytomies. Grouping previous children retained the same signed
paths. The [polytomy recheck](polytomy-recheck.json) records medians of 0.0408 s
versus 0.0120 s at 200 tips and 0.2362 s versus 0.0550 s at 500 tips. These are
warmed supplemental measurements, not replacements for the balanced/unbalanced
fresh-process grid. Use `recheck_polytomy.py` to reproduce them.

Memory improvements are not uniform: the final 100-taxon full workflow used
164.3 MiB peak RSS versus 150.1 MiB in the reference run; the 300-taxon workflow
and bootstrap cases were essentially unchanged. The retained optimizations have
clear runtime benefits, but no general reduction in whole-process memory is
claimed. The frozen reference and full raw runs remain available for future
allocator and matrix-storage investigations.

[Fit checks](fit-checks.json), generated separately by `check_fits.py`, record
sparse design sizes, residuals, convergence, and independent optimality checks
without adding report construction to the measured tree-only fitting calls.
