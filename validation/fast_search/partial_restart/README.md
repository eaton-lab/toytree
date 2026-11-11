# Resume guarded scaling without recomputing completed subtrees

This is development evidence for the phangorn parity goal, not a public release
announcement. The overall goal remains unmet.

## Finding and implementation

The 300-tip HKY complete-search profile attributed 5.71 seconds of a 12.97-second
profiled call to the pruning workspace's own time, versus 3.98 seconds to local
NNI refinement. A second instrumented run separated 149 forward calls (3.69 s)
from 46 reverse calls (1.37 s). Profiler timings are not benchmark measurements;
these exclusive kernel intervals must not be added to overlapping caller totals.
See `../complete_300_checked/profile*.{txt,json,pstats}`.

The adaptive forward path restarted the entire tree with full scaling when any
positive partial fell below 1e-64. The diagnostic in `../scaling_fallback` confirms
this on initial 300- and 500-tip HKY inputs at three length multipliers, and on
some gamma categories of the 100-tip GTR input. This is a guard activation count,
not evidence of an incorrect likelihood or a count of all optimizer evaluations.

The adopted implementation starts that scaled traversal at the affected parent.
It resets the incomplete parent and all later postorder nodes, preserving the
already valid descendant partials, log scales, and saved contributions. Tiny
priors and transitions still select full scaling before traversal begins. No
threshold, optimizer, acceptance tolerance, or final verification is relaxed.
NumPy behavior and public signatures/defaults are unchanged.

## Numerical and warm-runtime checks

`reference.py` freezes the previous pruning kernels. `kernel.py` is the measured
candidate; `source-manifest.json` records the original production and candidate
hashes. `check_and_time.py` checks complete site likelihoods and branch/model
scores against independent NumPy pruning, then measures ten evaluations per
sample, two warm-ups and five alternating measured pairs. On the 300-tip HKY
input, likelihood-only evaluation fell from 0.02482 to 0.00916 s; evaluation with
branch and frequency derivatives fell from 0.05789 to 0.04206 s.

`complete.py` compares complete joint searches using the previous and new kernels
under the same experimental fast policy. One full-case warm-up precedes five
alternating measured pairs, with one BLAS thread and CPU 2 affinity. Calls run
serially, without concurrent tests or benchmarks. Independent NumPy rescoring is
outside the timer. These are same-process warm timings; they are not peak-memory
measurements or a fresh comparison against phangorn.

| Input (2,000 sites, seed 17) | Previous | Partial restart | Reduction |
| --- | ---: | ---: | ---: |
| HKY, 100 tips | 2.697 s | 2.733 s | -1.3% |
| HKY, 300 tips | 13.534 s | 10.566 s | 21.9% |
| GTR + four gamma categories, 100 tips | 19.517 s | 16.647 s | 14.7% |

All 30 measured results completed without errors and recovered the generating
splits. Within each case, proposal/refit counts and stopping reasons matched.
The largest paired final likelihood difference was 2.91e-11; all results passed
independent rescoring using the existing tolerances. These favorable starts do
not replace the broader robustness panel. The 100-tip HKY control does not
activate the restart; its small timing difference is not a demonstrated benefit.

The focused test selection passed 24 tests. It includes an explicit preserved
subtree check, global guard fallbacks, impossible/unknown patterns, and independent
branch/model gradients on balanced, ladder, and star trees under constant,
invariant, and gamma mixtures, including reused contexts after model changes.
An initial test-fixture error omitted required HKY frequencies; that fixture was
corrected before the passing run. No numerical assertion or tolerance was weakened.

## Rejected alternatives

The neighboring `retained_transforms`, `fused_forward`, `split_forward`,
`blas_forward`, and `sensitivity_scores` directories retain other experiments.
Retaining quartet transforms gave only a small local gain without demonstrated
complete-search benefit. Fusing parent loops or separating arithmetic from
scaling was slower; replacing four-state transforms with BLAS was essentially
unchanged. Contracting branch derivatives with existing model sensitivities gave
only small evaluation gains. These prototypes were not adopted. Their forward
experiments initially missed the expensive full-tree fallback, motivating the
restart investigation. See `../pruning-experiments-summary.json` for raw median
summaries; timings from different experiments must not be compounded.

## Reproduce

Run the benchmark modules from the repository root with
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`. Use the toytree-dev
Python environment. Kernel timing and complete-search timing are separate:

```sh
python -m validation.fast_search.partial_restart.check_and_time
python -m validation.fast_search.partial_restart.complete
```

The complete primary panel, difficult-start recovery panel, empirical controls,
long alignments, and remaining memory costs still need evaluation. This change
removes redundant safe work; it does not establish parity.

## Production regressions and fresh reference comparison

The inference, core, distance, I/O, simulation, and modification selection passed
**3,520 tests**, with the existing alien-tree skip and one known unrelated
release-ledger wording test deselected. Ruff passes the changed production code,
new tests, and benchmark summary/harness. See `regressions.json`.

A fresh-process, five-repetition matched 300-tip HKY comparison gives a median
of **10.642 s** for production fast search and **4.464 s** for phangorn
2.12.1: **2.38×** phangorn runtime. Both methods recover the generating
splits; all ten measured endpoints pass independent NumPy rescoring. Raw data,
source snapshot, failures/missing-method accounting, and the independent checks
are in `phangorn/`. These runs include a full-case warm-up and a 300-second
per-repetition limit. The standard mode was deliberately omitted from this
reference-only comparison and remains explicitly missing in its full-panel
summary. The earlier before/after table is the appropriate paired evidence for
the optimization itself. Parity is still unmet.

The reference-only panel was subsequently extended to 500-tip HKY: five fresh
measured repetitions give 18.369 s for ToyTree and 7.273 s for phangorn (2.53×).
All ten additional endpoints pass independent rescoring and recover the generating
splits. These measurements precede the separate cache-lifetime cleanup.
