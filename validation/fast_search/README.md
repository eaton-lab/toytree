# Fast-search architecture: implementation record

The opt-in `search_mode="fast"` is implemented for fixed-model and joint search.
Standard public behavior is unchanged. **The predeclared practical-parity goal
is met for warmed 100–500-tip compiled fast searches**: geometric-mean runtime
1.134x phangorn, maximum 1.454x, with all numerical and recovery controls checked.
See [the final acceptance record](parity-acceptance.json) and
[the full matched panel](complete_vector_mixture/README.md). This is not universal
or cold-start parity; small-input overhead remains. Historical milestones below
retain their original status and must not be mistaken for the final result.

## Compiled-cache provenance correction (2026-10-12)

A clean-cache experiment exposed stale imported-helper compilation in the shared
Numba cache: an unchanged mixture kernel was about 20% faster using the existing
cache than when compiled from current source. Earlier measurements below remain
historical observations, but their correspondence to saved source is provisional.
Independent likelihood checks do not establish which helper binary was executed.
See `constant_point/` for the paired evidence and rejected specialization.

`complete_benchmark.py` now uses an isolated, source-bound cache, records versions,
snapshots all ToyTree Python sources and benchmark workers, and refuses to mix
changed source or settings into an existing output directory. `complete_isolated/`
is the replacement measurement series. No parity claim should use the earlier
ratios until reproduced with this cache discipline.

## Documentation policy during development

At the user's request (2026-10-12), ongoing optimization details belong in
development and validation records until the agreed phangorn parity goal is met.
Do not publish tutorial or changelog updates for individual speed milestones.
The recent experimental fast-search tutorial section and changelog entry were
withdrawn from public documentation and retained in `deferred-tutorial.ipynb`
(the complete executed notebook, with its original setup) and
`deferred-changelog.md`. Reassess these drafts against final validated behavior
before publication; their timings and scope are not release promises.

## Frozen reference and primary panel

`standard-source.zip` and its SHA-256 manifest preserve inference source before
the architecture changes. `prepare.py` saves 12 deterministic primary datasets:
100/300/500 taxa, 2,000 sites, HKY or GTR with four conditional-mean gamma
categories, and seeds 17/29. FASTA hashes, generating parameters, true trees,
and exact starting trees are in `inputs/manifest.json`.

The primary starts are three seeded NNI walk moves from truth, with inherited
lengths. They are deliberately favorable scaling cases, not representative of
arbitrary empirical starts; the quality panel must separately include noisy data,
distance-inferred starts, and difficult starts. A walk can revisit a topology;
actual starting RF distances are recorded, not assumed to equal six.

## First implemented component: compiled local refinement

The private `refine_local` adapter and compiled `refine` kernel replace repeated
general-purpose local optimization with up to five coordinate sweeps. They use
the inspected phangorn 2.12.1 `optimQuartet` schedule: relative likelihood stopping
at 1e-8, rollback of a decreasing sweep, and retention of the preceding state
when the candidate remains below the incumbent. ToyTree retains its stable scalar
Newton calculations, zero-length support, and existing mixture normalization;
this is not a claim of instruction-for-instruction equivalence to phangorn.

These local candidates are **not certified fits**. Their eventual caller must
verify whole-tree acceptance and certify the final reported result. The helper
does not bypass or modify current public inference. It checks stale caches,
charges failed numerical work, and leaves original trees and starting lengths
unchanged.

Five alternating measured pairs follow two warm-ups, one BLAS thread, CPU 2.
Cache construction and independent rescoring are outside the timer. Comparison
is against the existing compiled, screened local fitter:

| Neighborhood scan | Existing | Fast local refinement |
| --- | ---: | ---: |
| 30 tips, constant rates | 0.09444 s | 0.06954 s |
| 30 tips, gamma rates | 0.35236 s | 0.25292 s |
| 100 tips, constant rates | 0.32551 s | 0.23808 s |

This is a 26–28% local-scan reduction. No improving proposal found by the existing
fitter was missed in these cases, but fitted proposal scores need not be equal.
These measurements do not establish end-to-end speed or inference quality.

Twenty-two new tests cover all six nucleotide models, constant/invariant/gamma
mixtures, finite full-tree scores, rollback, unchanged inputs, stale-cache
rejection, failed-work accounting, and zero/1e-12/long branches. The combined
local, screening, and quartet selection passes **49 tests**. Ruff passes.

## Remaining implementation gates

1. Complete the 12-case 100/300/500-tip primary panel, empirical controls, long
   alignments, and exhaustive small-tree checks. The initial 24-case recovery
   panel is now recorded in `quality/`; it covers small, moderately divergent
   simulations and must not be generalized to large arbitrary empirical starts.
2. Target measured numerical-kernel costs before compiling more Python
   orchestration. The updated 500-tip profile attributes roughly 37% of time to
   already compiled local refinement, 16% to compiled forward pruning, and 18%
   to compiled reverse pruning. Investigate data layout and numerical-kernel
   reuse with complete-search measurements. Reuse across model changes must
   invalidate all dependent state.
3. Extend fast-mode support to explicit neighborhood audits and resumable adaptive
   allocation; current explicit fallbacks preserve those features' standard rules.
4. Assess peak memory and timeouts across the complete panel. The practical parity
   targets remain a geometric-mean ratio <=1.2 and no primary case >1.5, without
   omitted timeouts or quality deterioration relative to phangorn.
5. Native packaging is gated on meaningful complete-search gains. The native
   scalar-point experiment below does not meet the gate; no dependency was added.

## Scoped configuration and persistent local commits

`SearchConfig` is an immutable private policy snapshot. Its context-local scope
passes the selected pruning, NNI, branch-fitting, batching, and joint-start
policies through nested operations without changing `os.environ`. Outside a
scope, existing environment selections retain their behavior. Explicit backend
arguments still override inherited settings, including NumPy reference checks.
Nested failures restore the previous scope; independent async contexts do not
share policy changes. The public fast entry points now use this scoped policy.

`EdgeLikelihoodCache.commit_local` retains inward messages for the four unchanged
components of an accepted NNI, retargets their attachment keys, and rebuilds the
outward dependencies. It preserves the encoded alignment and array topology;
no ToyTree is created during the commit. Obsolete transition matrices are dropped
to bound cache growth. Refresh failures restore the original adjacency, lengths,
message objects, transition cache, and version. Previously captured local
proposals are rejected after a commit. Global changes to model, mixture, or
lengths still require rebuilding; batch commits were subsequently added as described below.

Five alternating measured pairs after two warm-ups, CPU 2, single-thread BLAS,
1,000 sites and the same prescribed local move compare old materialize-and-rebuild with
retained-state maintenance. Independent full-tree scores are checked outside
all timing regions. Raw measurements, source hashes, and environment details
are saved in `cache_benchmark.json`; `cache_benchmark.py` reproduces the run.

| Cache maintenance | Materialize and rebuild | Retain and refresh |
| --- | ---: | ---: |
| 100 tips, constant rates | 0.01737 s | 0.00816 s |
| 100 tips, gamma rates | 0.03909 s | 0.02120 s |
| 300 tips, constant rates | 0.04917 s | 0.02439 s |

This reduces the measured cache-maintenance cost by 46–53%. It excludes local
optimization, global refinement, and final certification, and therefore is not
a complete-search speedup or comparison against phangorn. These workloads use
the first available internal edge; broader edge placements remain part of the
full-search benchmark gate.

Eleven configuration tests cover validation, immutability, restoration, context
isolation, explicit override, and equality to legacy accelerated search (tree,
likelihood, work counts). Five cache tests cover repeated commits under NumPy
and Numba with constant/gamma rates, every-edge likelihood agreement, retained
array identity, stale proposals, unchanged source trees, bounded transitions,
and rollback after injected failure. The focused NNI/configuration selection
passes 158 tests. The inference suite after configuration integration passed
2,354 tests with one existing skip; a final run including persistent-cache
changes is recorded below.

Final regression result: the complete inference run passed 2,356 tests and
skipped one existing disabled test. Three synthetic scalar-objective fixtures
failed because they lacked the new proposal-validity hook. The fixture now
provides a no-op hook explicitly (it has no topology); derivative verification
and wrong-score rejection assertions are unchanged. All four tests in that file,
including the empirical search regression, passed on rerun. Thus all 2,359
collected active tests are covered by passing results; this is a full run plus a
targeted fixture-correction rerun, not a second clean full-suite run. Ruff passes
for the changed implementation, tests, and benchmark script.

## Integrated search and verified checkpoints

Fixed and joint search now accept `search_mode="standard" | "fast"` (default
standard). Multi-start and fixed-allocation perturbation forward the option;
ML workflow and bootstrap accept it through `search_kwargs`. The fast policy
selects compiled pruning and NNI, coordinate branch fitting, batching, and the
first-verified joint-start policy. This last policy can reach a different local
optimum from comparing every verified start; quality equivalence is not assumed.

A fast topology stage retains its array graph, directional messages, encoded
alignment, and compiled global-sweep work arrays across accepted moves. Batch
scores come from their actual combined graph. Distinct centers can share an
outer node only when they modify separate attachment slots; tests verify both
application orders and independent likelihoods. Standard batching retains its
original stricter six-node disjointness rule.

Intermediate coordinate sweeps use finite/bounds/likelihood checks. Their output
is not an optimality certificate. The final materialized candidate passes the
existing checked fitter and an independent NumPy pruning calculation. A full-fit
allowance is reserved before any exploration. Failure returns the independently
owned initial verified checkpoint, clears retained-move flags, reports the failed
attempt, and never claims completion. Requested neighborhood audits and adaptive
allocation currently fall back explicitly to standard search. Missing Numba also
has an explicit fallback. Public default settings remain unchanged.

## Complete-search pilot: matched models and inputs

`complete_shared_checked` contains one full-case warm-up plus five measured
repetitions per program, CPU 2, one BLAS thread, 2,000 sites and 100 taxa. The
parent enforces 300 seconds for each repetition, with a separately bounded
startup phase. Fresh Python processes first warm the required kernels on a small
case; cold warm-up time and peak process memory are recorded separately.
`implementation.zip` freezes the inference source used for these runs.

| Matched workload | Previous accelerated search | Persistent fast search | phangorn 2.12.1 |
| --- | ---: | ---: | ---: |
| HKY, seed 17 | 4.297 s | 3.448 s | 1.824 s |
| GTR + four gamma categories, seed 17 | 23.573 s | 19.224 s | 9.747 s |

Fast search saves 19.8% and 18.4%, respectively, but is still **1.89 and 1.97
times phangorn's runtime**. Every ToyTree run completed without errors; all three
methods recovered the true topology (RF zero). Independent NumPy rescoring of
all 30 measured outputs agrees with their reported likelihoods. ToyTree scores
agree across its two modes and are about 0.00022/0.00039 log-likelihood units
higher than the R results. These tiny score differences are not evidence of
better biological inference. Phangorn completion here means normal return from
`optim.pml`, not an equivalent ToyTree optimality certificate.

Run `complete_benchmark.py` as a module for selected manifest indices, then
`check_complete.py` on the output directory. The checker requires five valid
repetitions before reporting a median and does not claim that a partial panel
establishes parity. `complete` contains the earlier conservative-batching pilot.
`complete_shared` preserves an integration failure: shared-flank scheduling was
not forwarded to its transaction, so fast searches returned initial checkpoints.
Those shortened failed searches are not included as speedups. A driver-level
regression test now checks the forwarding contract.

The paired shared-flank experiment independently reduced scans from four to three
on the HKY case (776 to 582 proposals), with unchanged final topology and score.
Raw results are in `shared_flanks`. Timings drift between sessions, so its
absolute times are not substituted into the matched table above.

## Rejected kernel experiments

Profiling the first complete pilot identified compiled local refinement as the
largest remaining single cost. Validation-only experiments tried adaptive local
normalization, BLAS projection, Fisher log-edge steps similar to phangorn's
schedule, hoisted scalar invariants, and a C spectral point routine invoked from
Numba. Each retained result was checked with the original local evaluator.
None met the adoption gate: most were slower; the native point gave only a small
constant-rate gain and was slightly slower for gamma rates. The C build uses
`-O3 -fno-fast-math -ffp-contract=off`, with cancellation delegated to the existing
positive-state calculation. It lives only in validation and adds no production
compiler or binary dependency. See `experimental-kernels-summary.json` and each
experiment's raw five-pair records. Changing implementation language alone did
not remove the measured gap.

## Current regression and documentation checks

The final inference, core, distance, I/O, random-tree, and modification selection
passed **3,509 tests**, with one existing disabled alien-tree skip and one known
unrelated release-ledger documentation test deselected
(`test_public_docs_have_scoped_statuses_without_selector_claims`). It requires
wording absent from the unchanged time-tree overview. New tests cover policy
forwarding through multi-start, perturbation, ML workflow, and bootstrap; explicit
adaptive fallback; failed final certification; reserved fit budgets; and shared
flank transactions across three seeds with constant and gamma rates.

The sequence-search tutorial was executed and saved with the new opt-in example.
Historical acceleration details were moved into `historical-acceleration.md` to
keep the tutorial focused on choices and interpretation. The first execution
attempt could not open Jupyter's local socket in the sandbox; the authorized
retry completed successfully. No numerical assertion was bypassed.

The rebuilt site was served from its isolated build directory and inspected in
the in-app browser at 1280- and 640-pixel widths. The new explanation, standalone
call, executed output, and validation links were legible without overlapping
content. The example reports effective mode `fast`, `no_improving_nni`, and log
likelihood -6654.414077815971. Temporary viewport overrides were reset. Ruff
passed for the changed production modules and focused tests.

## Continued development: guarded pruning restart

The next investigation expanded matched comparison to 300-tip HKY and found
that whole-tree pruning, particularly repeated full scaled restarts, dominates
more of the larger workload. The accepted change preserves valid descendant
calculations when switching to scaled pruning. Five-pair complete-search
comparisons measured 21.9% improvement for 300-tip HKY and 14.7% for 100-tip
GTR+gamma, with unchanged checked outcomes; the non-triggering 100-tip HKY
control was essentially unchanged. See `partial_restart/README.md`, raw results,
and frozen kernels for the distinction between these measurements and matched
phangorn comparisons. Other local, BLAS, and loop-layout prototypes were retained
only as rejected experiments. Public documentation is intentionally unchanged.

The comparison summarizer now retains timed-out or missing phangorn outputs,
rather than discovering cases solely through successful reference results. A
regression test checks that a failed reference remains visible and cannot
establish parity. `complete_benchmark.py` can select a subset of methods with
`TOYTREE_PARITY_MODES`; omitted methods remain missing in the full-panel summary.

The subsequent `quality/` panel records 24 predeclared small datasets spanning
distance-derived and independently random starts, short/missing data, and model
mismatch. All 72 method results passed independent rescoring. Fast search matched
the accelerated standard endpoints throughout; phangorn selected a different
higher-recovery/lower-likelihood topology in one case. See the detailed record
for counts and scope limits rather than assuming identical biological recovery.

A subsequent lifetime change frees exploratory likelihood workspaces before final
certification. Five fresh-process pairs on 500-tip HKY reduced median peak RSS
from 1,126 to 763 MiB (32.2%), with bit-identical paired trees/scores/work. Runtime
changed only 1.9%. `cache_lifetime/` preserves the previous driver, measurements,
and updated exclusive profiling; the remaining dominant work is already compiled.

The final combined source passed 3,523 inference/core/distance/I/O/simulation/
modification tests, with the same existing skip and unrelated documentation-test
exclusion. The latest matched reference measurements after partial restart are
2.38× phangorn for 300-tip HKY and 2.53× for 500-tip HKY; these precede the later
lifetime-only cleanup, whose own paired timing changed just 1.9%. Do not combine
independent experiment timings into a claimed final ratio. The overall goal
remains unmet and no public documentation was changed in this development pass.

## Retained local transforms (clean-cache validation)

Rechecking earlier prototypes with isolated compilation recovered a useful
optimization: retain unchanged pendant transitions and contributions during
local refinement. `retained_checked/` records five paired complete searches on
three cases, with 6.08%, 10.17%, and 6.25% lower median runtimes. All 30 measured
searches pass independent scoring and preserve topology, work counts, and stop
status. The production kernel now uses this reuse; 66 focused fresh-cache tests
pass. This is another bounded improvement, not phangorn parity. Public docs
remain on hold.
