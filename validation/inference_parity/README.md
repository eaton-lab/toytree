# Progress toward phangorn speed parity

This stage compiles checked transition-matrix construction in the existing
optional full-pruning and local-NNI backends. It does not change optimizer
settings, search budgets, numerical derivative checks, tolerances, or public
APIs. NumPy remains the default. Both accelerated paths require the existing
`toytree[acceleration]` extra.

## Design and correctness

The serial Numba kernel evaluates four-state reversible spectral transitions,
checks finite/nonnegative scaled lengths, finite probabilities, negative
probabilities, and row sums using the existing bounds. It then applies the
existing rounding cleanup and row normalization. Zero lengths produce exact
identity matrices. Fast math is disabled. The reference NumPy path is unchanged.

Tests compare all six supported nucleotide families against the NumPy path and
independent SciPy matrix exponentials. Invalid distances and corrupted spectral
data exercise failure checks. Existing full-pruning and NNI tests additionally
cover mixtures, ambiguity, derivatives, trees of different shapes, and independent
numerical verification. Compiled arithmetic need not be bitwise identical.

## Reproduction

Run from the repository root in the environment containing the acceleration
extra and the test dependencies:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.inference_parity.benchmark
Rscript validation/inference_parity/reference.R
python -m validation.inference_parity.check
python -m validation.inference_parity.transitions
python -m validation.inference_parity.profile
python -m validation.inference_parity.environment
```

`benchmark.py` interleaves three repetitions per configuration in fresh processes,
warms compilation before timing, and applies a 300-second worker limit. Both modes
use compiled pruning, compiled local likelihoods, and prepared observations.
The before mode substitutes the frozen NumPy transition implementation from the
previous validation record. This isolates transition construction rather than
comparing against an older search algorithm. `check.py` independently rescores
all endpoints with the frozen NumPy pruning implementation and checks topology,
search work, stop reasons, verification flags, and likelihoods within 1e-7.

The first exploratory measurements overlapped regression testing; these are
retained separately and excluded from the reported timing comparison. The final
measurements run after tests finish. Other host activity and thermal variation
remain possible. These are small empirical workloads, not a scaling claim.

The phangorn comparison uses the same starting trees and HKY family, with
`statefreq="estimated"`, no rate mixture, and three warm repetitions. Search and
acceptance strategies differ. ToyTree's woodmouse case exhausts its refit budget;
the mammal case reaches coordinate stall. Neither is a global-optimum guarantee,
and phangorn's stopping criterion is not ToyTree's neighbor-verification contract.

## Measured results

Three warm repetitions, seconds per complete bounded search:

| Dataset | Before, median (range) | After, median (range) | Reduction | phangorn median |
| --- | ---: | ---: | ---: | ---: |
| woodmouse, 15 taxa × 965 sites | 2.896 (2.350–3.036) | 1.992 (1.685–2.255) | 31.2% | 0.041 |
| laurasiatherian, 20 taxa × 3,179 sites | 16.692 (16.606–16.742) | 13.680 (13.476–13.963) | 18.0% | 0.256 |

The optimized ToyTree searches remain approximately **49× and 53× slower**
than these phangorn searches. These ratios include different search and
verification work, not just language or kernel differences. Peak process memory
is effectively unchanged: about 218 MiB and 233 MiB, including the compiler.

All 12 before/after endpoints preserve topology IDs, proposal counts, full-refit
counts, stopping reasons, and verification flags. Scores agree within 1e-7 and
are independently checked with frozen NumPy pruning. The phangorn results are
also independently rescored; their maximum discrepancies are recorded in
`phangorn-rescored.json`. Neither comparison establishes global optimality.

Isolated checked transition construction is faster for distinct lengths at all
measured sizes (5, 200, and 1,000 edges), with one or four categories. On 1,000
identical lengths the previous full-pruning implementation benefits from
computing only one unique transition; the compiled implementation is roughly
equal in speed (ratios 0.96–0.99). These are warm microbenchmarks, not whole-fit
predictions. First-call compilation cost is excluded from the timing table.

## Regression and documentation checks

- Both compiled backends: **2,105 passed, 1 skipped**, with two expected
  deprecated-parsimony warnings (`compiled-tests.txt`).
- Default inference, core, distance, and rooting regressions: **2,611 passed,
  1 skipped**, with the same warnings (`default-tests.txt`).
- The skip is the existing alien-tree redesign placeholder.
- Updated search tutorial prose and changelog; republished saved notebook
  outputs without reexecuting unchanged examples. Documentation rebuilt
  successfully and the changed guidance was inspected at desktop and 620-pixel
  widths.

## Profile and next target

The mammal profile still performs 272 local proposal fits and 79 full fits.
Its 33,517 compiled transition calls take about 0.21 seconds cumulatively;
transition construction is no longer a dominant cost. The full-fit frames
account for about 9.6 seconds, local proposal fitting for 5.6 seconds, and
adaptive numerical derivatives for 2.6 seconds. These cumulative costs overlap
and must not be added. Profiled timings include instrumentation overhead and
are not the before/after benchmark table. Python call counts fall from about
7.0 million to 4.1 million. `before.txt` and `after.txt` retain the detailed
profiles; optimizer evaluation counts can differ slightly through rounding even
though search decisions and endpoint scores remain equivalent.

## Remaining work

Parity is not achieved. An [incremental coordinate warm-start experiment](../incremental_branch)
subsequently passed directional-message checks but made verified fits slower;
that prototype is not enabled. A direct compiled coordinate solver remains a
possible larger target, requiring independent convergence and edge-allocation
validation. The [single-rate NNI study](../single_rate_nni) instead measures
removal of unnecessary mixture reduction for one-category searches. Local mixture reduction and numerical probe overhead
are further profiling targets. Do not equate faster kernels with equally faster
complete searches, remove verification to manufacture parity, or infer universal
model/search superiority from two examples.
