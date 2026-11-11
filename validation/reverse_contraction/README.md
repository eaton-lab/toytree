# Reverse-pass experiments: not adopted

Two compiled reverse-pruning alternatives were tested after the cached scalar
probe optimization. Neither showed a useful complete-search benefit, so neither
is connected to production code. The current production kernel remains unchanged.

`reference.py` freezes the production kernel. `candidate.py` derives branch
scores by contracting accumulated transition sensitivities with transition
length derivatives when model gradients are requested. This avoids separately
accumulating per-pattern branch scores, but changes summation order.

`binary.py` instead specializes binary parents: the outside message uses the
other child's contribution directly, avoiding general prefix/suffix products.
It retains sibling normalization, including direct division for subnormal
normalizers, and preserves the general path for unary nodes and multifurcations.
This prototype does not combine the sensitivity-contraction change.

## Measurements and decision

The search harness uses all current optional acceleration, screening, and
compatible batching. Five alternating measured pairs follow two warm-up pairs;
only the reverse kernel changes. Timings include the public search call, while
external rescoring and instrumentation are outside the timer. BLAS uses one
thread and no test or other benchmark was run concurrently.

| Alternative | Dataset | Reference median (s) | Prototype median (s) |
|---|---|---:|---:|
| Sensitivity contraction | woodmouse | 0.2816 | 0.2807 |
| Sensitivity contraction | mammals | 1.6379 | 1.7068 |
| Binary specialization | woodmouse | 0.2938 | 0.2930 |
| Binary specialization | mammals | 1.6599 | 1.6786 |

These results do not demonstrate a speed improvement. Mammal medians are 4.2%
and 1.1% slower, respectively; host timing variation precludes treating these
small differences as precise regression estimates. There is no reason to add
production complexity for these results. The retained raw pairs are authoritative;
do not compare their absolute times against a different day's phangorn run.
No fresh phangorn comparison was needed because neither optimization was adopted.

Sensitivity contraction also had mixed fixed-topology fit results: 30-tip HKY
with four gamma categories improved from 0.7148 to 0.6984 seconds, 30-tip GTR
went from 0.3931 to 0.4017 seconds, and 100-tip HKY went from 1.1546 to 1.1496
seconds. These are three paired medians after warm-up, with 1,000 sites. Small
kernel changes do not explain the remaining several-fold complete-search gap.

## Numerical checks

`check.py` rescores all 40 empirical endpoints using the frozen NumPy pruning
implementation. Every score agrees within 1e-7 log-likelihood units. Paired
searches have the same topology, proposal/refit counts, stopping reason, and
completion/verification flags. These limited examples are not a general proof
of numerical equivalence, nor of recovery of the global optimum.

The binary candidate passed 282 existing pruning, gradient, parameter-fitting,
and verification tests in 7.23 seconds. These include independent reference
scores, model and branch derivatives, rate mixtures, ambiguous observations,
nonbinary trees, scratch-buffer poisoning, and injected verification failures.
The focused suite was used for prototype assessment, not as a release gate;
production was not modified. No correctness tolerances were relaxed.

## Reproduction

Run from the repository root in the development environment:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.reverse_contraction.scaling
python -m validation.reverse_contraction.benchmark
python -m validation.reverse_contraction.binary_benchmark
python -m validation.reverse_contraction.check
python -m validation.reverse_contraction.test_candidate
```

Source hashes and package versions are recorded in `environment.json`.
`summary.json` contains the paired timing medians. Work instrumentation is
separate in `production-work.json` and `binary-work.json`.

The next investigation should measure the joint fitter's complete evaluation
schedule and model-gradient pruning cost. The previous profile attributes most
remaining time to joint fits; these experiments indicate that two intuitive
reverse-pass rearrangements do not materially reduce it. Any change in fitting
schedule needs explicit convergence and endpoint-quality comparisons, rather
than removal of verification checks to improve timing.
