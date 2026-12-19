# Conditioning joint branch/model optimization

Joint fitting now optimizes branch lengths in scaled coordinates while retaining
model coordinates and all verification in their original units. For a branch
start `t`, the fixed scale is `sqrt(max(t, 1e-4))`: local branch curvature is often
approximately inverse to length. The floor keeps zero-length starts representable.
The optimizer's feasible domain is unchanged, including exact zero branches.

L-BFGS-B receives transformed bounds and chain-rule gradients. Its gradient target
is tightened by the smallest scale when necessary, never loosened. Results return
to original coordinates before fresh gradients, numerical derivatives, stationarity,
feasible-neighborhood probes, or reporting. SLSQP fallback remains unscaled. The
unused approximate inverse Hessian in transformed units is discarded. Both
existing deterministic starts are retained. Public APIs/defaults are unchanged;
the improvement also applies with NumPy pruning, without optional dependencies.

## Paired measurements

Three alternating warmed repetitions, single-threaded numerical libraries:

| Fully verified fixed-topology fit | Reference median | Scaled median |
| --- | ---: | ---: |
| woodmouse HKY | 0.768 s | 0.099 s |
| mammal HKY | 0.849 s | 0.316 s |
| 30-tip HKY, four gamma categories, 1,000 sites | 1.870 s | 0.798 s |
| 30-tip GTR, 1,000 sites | 2.049 s | 0.590 s |
| 100-tip HKY, 1,000 sites | 2.768 s | 1.261 s |

| Complete search, default optional-audit setting | Reference median | Scaled median |
| --- | ---: | ---: |
| woodmouse | 1.444 s | 0.443 s |
| laurasiatherian | 4.517 s | 3.387 s |

These complete-search gains are about 69% and 25%. All twelve endpoints retain the
same topology, proposal/refit counts, stop conditions and audit flags. All twelve
empirical fixed fits and twelve search endpoints were independently rescored using
frozen NumPy pruning within 1e-7. Larger simulated fits retain all public numerical
acceptance checks and are separately rescored at their fitted parameters. Their
reference/scaled likelihood differences are below 1e-6. These are local optima,
not evidence of a globally optimal topology or of phangorn parity.

## Tests and limitations

New tests explicitly verify forward/backward coordinate conversion, chain-rule
gradients, finite and infinite bounds, zero starts, unchanged caller options,
and the unscaled fallback. Existing injected-endpoint verification tests now inject
at the original-unit solver boundary, preserving their purpose. The first run's
only failure required bitwise equality after a multiply/divide round trip; the
observed one-unit rounding difference is now tested explicitly with a one-ULP bound.
No existing numerical acceptance tolerances were increased.

The scale is a fixed preconditioner, not an estimated statistical covariance or
an uncertainty measure. Effects can vary with branch lengths, parameter selection,
bounds and data. Failure still follows the existing verified fallback/error policy.
This study does not remove optional neighborhood audit costs or any mandatory
correctness checks. Memory/startup benefits are not claimed.

## Reproduction

Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`. Run modules
`validation.joint_conditioning.benchmark`, `.scaling`, `.search`, and `.check`.
`reference_parameters.py` freezes the previous joint fitter with absolute imports;
`candidate.py` preserves the measured scaling prototype. Production implements the
same transformation in `_joint_minimize`. Raw times and diagnostics are retained
in the JSON files. Do not run benchmarks concurrently with CPU-heavy tests.

## Final checks and remaining gap

The accelerated inference/core/distance/rooting selection passed 2,711 tests;
default inference passed 2,220 tests. Each has one intentional alien-tree skip and
three warnings. The focused scaling/verification selection passed 23 tests. The
changelog was rebuilt and its rendered heading/link checked. Versions and source
hashes are recorded in `environment.json`, with counts in `regressions.json`.

A fresh sequential phangorn run returned medians 0.040 seconds (woodmouse) and
0.252 seconds (mammals), versus ToyTree's 0.443 and 3.387 seconds. ToyTree therefore
remains about 11× and 13× slower on these examples. All six R endpoints independently
rescore within 1e-7 and match ToyTree topology; input topology and path lengths also
match. Both tools estimate HKY base frequencies, but their optimization strategies,
tolerances, and validation work differ. See `comparison.json`, `reference.R`, and
`R-session-and-evaluator.txt`. No speed-parity claim is made.

The woodmouse fixed-fit solver record fell from 925 total iterations and an SLSQP
fallback to 64 iterations with L-BFGS-B alone. The mammal fixed-fit record fell
from 204 to 62 iterations. This is reduced optimizer work, not skipped numerical
verification. A useful next experiment is applying the same conditioning principle
to local NNI fitting, now the dominant remaining search cost.
