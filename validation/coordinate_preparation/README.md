# Coordinate cache preparation

This pass reduces preparation overhead inside the opt-in coordinate branch
fitter without changing optimizer steps or acceptance tolerances. Directed edges
own reusable message/scale arrays; invalidation marks them unavailable while
retaining storage for the next rebuild. Retiring the cache releases the buffers.
Model constants are prepared once, and a serial compiled projection builds edge
coefficients and scales without intermediate weighted arrays. Borrowed edge data
must be consumed synchronously before a subsequent update.

`reference.py` freezes the preceding production preparation path. Both variants
use the same scalar optimizer and public independent verification. Fixed-fit
measurements use three warmed, alternating repetitions on the stored HKY
30/100/300-tip, 2,000-site fixtures. Numerical threads are limited to one.

| Tips | Before median | After median |
| --- | ---: | ---: |
| 30 | 0.1833 s | 0.1746 s |
| 100 | 0.7094 s | 0.6805 s |
| 300 | 3.2756 s | 2.7562 s |

The 300-tip timings varied across the run; each paired comparison improved
(about 8–19%), rather than demonstrating a universal 16% gain. All saved scores
were identical between versions and independently reproduced by the frozen
NumPy scorer. See `fixed.json` and `fixed-summary.json` for complete timings,
solver reports and endpoints. These results compare preparation implementations,
not the earlier SciPy optimizer or total search performance.

Reproduce from the repository root with `OPENBLAS_NUM_THREADS=1`,
`OMP_NUM_THREADS=1`, and `MKL_NUM_THREADS=1`:

```bash
python -m validation.coordinate_preparation.benchmark
python -m validation.coordinate_preparation.check_fixed
python -m validation.coordinate_preparation.search
python -m validation.coordinate_preparation.check_search
python -m validation.coordinate_preparation.memory before
python -m validation.coordinate_preparation.memory after
python -m validation.coordinate_preparation.check_kernel
python -m validation.coordinate_preparation.check_updates
```

Search measurements alternate fresh processes, warm compiled kernels, and enforce
a five-minute limit per process. The reference is patched only inside measurement
processes; production has no new backend switch or public argument.

## Search and memory results

The matched complete-search medians were 1.855 → 1.795 seconds for woodmouse and
12.703 → 12.516 seconds for laurasiatherian. The ranges overlap substantially;
these 1–3% differences do not demonstrate a reliable search improvement. Every
saved result retained the same topology, score (1e-7 absolute tolerance), work
counts, stopping condition and audit flags. Frozen NumPy rescoring independently
verified all 12 endpoints. `summary.json` contains the individual timing ranges.
The woodmouse search still exhausts its configured refit budget; the mammal
search still stops at a coordinate stall rather than proving a global optimum.

Fresh-process peak memory on the 300-tip fixed fit was 402.2 MiB before and
404.2 MiB after, including a small warm-up and compiler/runtime storage. This
approximately 0.5% difference is small; retaining buffers does not eliminate the
likelihood cache's substantial baseline memory cost.

This is a fixed-fit preparation improvement, not attainment of phangorn speed
parity. The larger remaining search target is local NNI scoring/optimization and
its repeated numerical probes. Those checks must remain independent; subsequent
work should cache unchanged factors during probes rather than remove checks or
relax their acceptance thresholds.

## Next bottleneck: local numerical probes

`probe_counts.py` instruments one warmed mammal search without changing any
optimization or verification. It recorded 4,599 optimizer calls requesting a
gradient, 272 additional gradient evaluations, 10,350 scalar numerical-derivative
probes, and 3,264 other scalar calls. The latter are the two starting-score
checks and ten feasible-neighborhood probes for each of 272 candidates.
Numerical derivative plus neighborhood probes therefore account for roughly
71% of local likelihood calls; including initial checks brings scalar calls to
74%. This is a count of calls, not a wall-time attribution: scalar and gradient evaluations cost different
amounts. The independently rescored endpoint and work counts are retained in
`probe_counts.json`.

The next experiment should factor each candidate's final five-edge likelihood
around the single edge perturbed by a verification probe. Precompute the unchanged
sides once, require their baseline to agree with the complete local scorer, and
use them only for single-coordinate probes. Keep the analytical gradient from
the existing kernel, all adaptive step refinement, feasible perturbations and
final acceptance gates. Differential tests must compare probe values against the
complete five-edge calculation, including zero edges, ambiguity and rate mixtures,
before enabling this path.

## Regression validation

The final compiled-backend inference/core/distance/rooting run passed **2,630
tests**, with one intentional alien-tree skip. All 34 focused backend/buffer
tests also passed under default pruning. Three warnings in the broad run were
two existing deprecated-parsimony warnings and an expected upper-bound warning.
The production projection passed 360 independent scalar score/gradient cases,
curvature finite differences, and 180 arbitrary cache updates. Buffer identity
and independent per-direction storage are checked explicitly. A missing GTR
exchangeability vector in the new test fixture was corrected before the final
full run; no production failure remains. `regressions.json` preserves counts.
Relevant files pass Ruff. Public signatures and default backend selections are
unchanged, so tutorial examples and saved figures were not changed in this pass.
