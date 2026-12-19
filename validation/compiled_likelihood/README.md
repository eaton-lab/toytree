# Likelihood acceleration: experimental kernels and checked restart recovery

This study separates numerical kernel speed from optimizer/search work. Optional
Numba code is confined to this validation directory. Public inference retains its
NumPy implementation, signatures, defaults, tolerances and dependencies.

## Implemented experiments

- `adapters.py` batches the five local NNI transitions across all rate categories,
  retaining finite/stochastic checks, exact identity at zero, clipping and row
  normalization. Its NumPy contractions are extracted from the reference method
  to isolate the effect of batching; this deliberately depends on private code.
- `kernels.py` implements serial, `fastmath=False` pruning/branch derivatives and
  five-edge NNI likelihood/derivatives. Four-state scratch arrays are reused
  across patterns. No parallel runtime or new compiled package is required by
  ToyTree. Numba is needed only to run these experiments.
- The temporary benchmark adapter restores methods even on failure. It is
  process-local, not thread-safe, and is not a supported inference backend.
  Full-pruning model derivatives and captured/reused category states retain the
  reference implementation; mixture tests verify these fallbacks too. NNI kernels
  support multiple categories, including a zero-rate category.
- `pilot/` retains the first allocation-heavy prototype and its partial timing
  record. That exploratory run was deliberately stopped when a regression on the
  larger alignment and changed search failure status appeared. It is not a full
  three-repetition acceptance study. The current kernels remove per-pattern
  product/context allocations identified in that prototype.

## Scientific acceptance precedes speed

Differential tests cover all six nucleotide families, ambiguity policies, zero
and short branches, mixtures, unknown sites, unary nodes and multifurcations.
They compare likelihoods and branch derivatives at existing tolerances and check
independent finite differences. Invalid transitions and exception-safe restoration
are tested. No acceptance tolerance was widened to accommodate compiled code.

Kernel agreement does **not** establish search equivalence. Tiny arithmetic changes
can change a line search, particularly on flat or boundary optima. The saved search
records retain numerical failures, stop reasons, budgets, scores, histories and
independent rescoring. A shorter run that fails verification is not a speedup.
Acceptance is evaluated on the corrected prototype in the final timing record;
earlier failed runs remain explicitly excluded from speedup claims. Even a
successful prototype is not automatically a supported public backend.

The batched NumPy path is the lower-risk candidate for a subsequent production
change. The compiled local kernel is promising, while full pruning remains
workload-dependent. Do not disable checks, loosen thresholds or accept a failure
because its likelihood is high.

### The integration failure discovered by whole-search validation

`pilot/buffer-contract/results/verification-diagnosis.json` records why an earlier
prototype failed. At the same coordinates its analytic objective and gradient
matched the reference (gradient difference about 3.5e-16), but the edge verifier
was consuming stale forward partials and log scales. The array-only kernel had
returned correct values without updating those context buffers. This could cause
large erroneous verification discrepancies depending on their previous contents.
The corrected adapter updates both buffers, and a regression deliberately poisons
them before constructing edge probes. Every cached edge score must then match
fresh reference pruning. The checks and their tolerances are unchanged. The
superseded results are diagnostic evidence, not qualified search speedups.

## Corrected prototype measurements

Single-thread medians of three warmed runs (2026-10-11):

| Workload | NumPy reference | Batched transitions | Compiled combined | Combined runtime reduction |
|---|---:|---:|---:|---:|
| Woodmouse search, 15 tips / 965 sites | 6.485 s | 5.777 s | 4.627 s | 28.7% |
| Mammal search, 20 tips / 3,179 sites | 32.436 s | 30.463 s | 26.809 s | 17.4% |

All final repetitions preserve topology, likelihood within 1e-7, stop and completion
status, proposal count and full-refit count. Woodmouse deliberately stops at its
30-refit budget; the mammal case reaches a coordinate-wise stall. Neither is a
claim of global optimization. The latter is the exact start that historically
exceeded five minutes under heavy host load; its old timeout was not overwritten.

On identical evaluations, compiled NNI is **3.49x / 2.59x** faster for these two
alignments. Compiled pruning is **4.57x** faster on woodmouse but **14.4% slower**
on the larger alignment. The larger case benefits from NumPy's bulk pattern
operations; this pattern-wise compiled traversal plus required state writes is
not an improvement there. Do not route all workloads through compiled pruning.
Transition batching alone lowers search runtime by 10.9% and 6.1%, respectively.

The twofold kernel target and 20% representative-search target are met on
woodmouse, but the search target is not met on the larger case. Host load and
individual timings are saved rather than implying dedicated benchmark hardware.
The first fresh-cache JIT calls cost about **3.00 s** for pruning and **0.74 s**
for NNI (including their first evaluation); warm-search gains exclude this cost.
For one small fit, compilation can eliminate the advantage. These measurements
support continued optional Numba development, especially the local kernel, rather
than adding a mandatory dependency or promising a universal speedup.

## Restart recovery (production bug fix)

The existing branch fitter only retried successful L-BFGS-B results with a large
projected gradient. A finite `ABNORMAL_TERMINATION_IN_LNSRCH` was rejected before
trying SLSQP, including near-optimum restarts. It now permits that specific failure
class to use the same bounded fallback. SLSQP must report success and pass the
unchanged derivative, projected-gradient, improvement, non-worsening and flatness
checks. Failed retries and iteration limits still raise. Work from both solvers is
counted; each stage retains its existing iteration cap.

`restart-audit.json` reruns the original woodmouse failure without overwriting its
historical record. It reaches `coordinate_stall` with both fixed-model and joint
neighbor verification true, 48 proposals, 51 full refits, and a rescored likelihood
of -1758.4805100422288. This is a verified local audit, not a global optimum.
Regression tests force abnormal stops to exercise the fallback deterministically,
and confirm that unsuccessful retries are never accepted.

## Reproduction

From the repository root, in an environment with optional Numba installed:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m pytest tests/infer/test_compiled_likelihood_prototypes.py tests/infer/test_branch_linesearch_fallback.py
python -m validation.compiled_likelihood.cold
python -m validation.compiled_likelihood.benchmark
python -m validation.compiled_likelihood.summarize
python -m validation.compiled_likelihood.compatibility
python -m validation.compiled_likelihood.profile
python -m validation.compiled_likelihood.diagnose
python -m validation.compiled_likelihood.reference_inputs
Rscript validation/compiled_likelihood/reference.R
python -m validation.compiled_likelihood.check_reference
```

The benchmark skips existing search records; use a separate output copy for a
fresh study. It warms both dispatchers before timing searches, measures three
repetitions in fresh processes, caps each worker at five minutes, records host
load, and retains unfinished cases. Kernel rows are three batches of 100 calls.
First-call compilation is measured separately with a fresh Numba cache in
`cold.json`. Peak process RSS includes imports and warming both backends; these
rows are **not** a comparison of backend-specific memory use. Data come from the
[empirical study](../empirical_search), with its provenance and exact selections.

`results/environment.json` records numerical-library versions, thread settings and
source hashes. `results/summary.txt` separates kernel timings from search outcomes.
Profile cumulative times overlap; they must not be summed. Profiling runs are not
used as uninstrumented timing repetitions.

## Why phangorn is faster

`reference.R` times public `pml` evaluation and `optim.pml` on matching starts,
alignments and initial HKY parameters, saving all repetitions and R's session.
The saved `pml.fit` implementation invokes native `.Call("PML0", ...)`. ToyTree's
reference evaluator repeatedly dispatches small NumPy operations; batching and
fusing those operations demonstrably reduce evaluation overhead.

But the search gap is not just Python versus compiled arithmetic. ToyTree performs
independent derivative checks and many full neighbor refits; the profiled search
records quantify that work. The two searches use different optimizers, edge
bounds, stopping rules and neighborhood work. `pml` includes preparation while
ToyTree's kernel timings reuse prepared states. Neither comparison is an
apples-to-apples estimate of the benefit of changing programming language.
Retain these distinctions when reporting speed; compiled kernels alone do not
promise phangorn-like search times.


### External timing and work attribution

The matched-start phangorn search medians were 0.026 s (woodmouse) and 0.225 s
(mammals), with final scores -1758.75664361866 and -26784.3263198953. ToyTree's
searched scores were -1758.480510042234 and -26738.726494089467. Different endpoints
and stopping/verification work prevent attributing this entire gap to compilation.
All six R endpoints were independently rescored within 3.7e-12; public `pml`
evaluation medians (including setup, no gradient) were 0.75 ms and 1.07 ms.

Reference profiling counts 2,126 / 3,816 full-category evaluations, 6,443 / 18,490
local NNI evaluations, 484 / 1,606 adaptive derivative checks and 107 / 360 SciPy
minimizations for woodmouse / mammals. For mammals, cumulative full-category and
local times were 18.64 s and 14.53 s; derivative verification was 7.92 s and
transition construction 6.43 s. These **overlap**, include profiling overhead, and
must not be summed or compared directly with uninstrumented medians.

The next acceleration target is the compiled local NNI path with its batched
transitions, tested independently as an optional backend. Full-pruning work needs
a pattern-batched design before large-alignment adoption. Separately, investigate
redundant optimizer/refit work while preserving verification guarantees. Broad
workload, platform, mixture and installation testing should precede supported
Numba packaging; this study does not justify Rust/Cython migration or removal of
independent checks.


## Regression outcome

The full inference suite passed **1,827 tests**, with one intentional alien-tree
skip. Related core, distance, random-tree and rooting tests passed **535 tests**.
This includes 33 new prototype/fallback tests. Ruff and the isolated documentation
build passed; the generated changelog heading and validation link were checked.
`regressions.txt` contains the test output. `execution.json` preserves one test
command's path error and its successful corrected run rather than hiding it.
No instructional figures or notebook examples were modified in this study.
