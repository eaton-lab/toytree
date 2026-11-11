# Search-recovery results

137 strategy runs and 5 exhaustive dataset references.
Likelihood comparison margin: 0.0001 (reporting only; fitting tolerances unchanged).
Each strategy has the same allowed total proposals and full fits within a case.
Actual work and elapsed time differ. These are single diagnostic timings, not speed benchmarks.

Independent study phases overlapped; elapsed times are descriptive, not a speed comparison.

## Exhaustive six-tip references

| Scenario | Seed | Topologies with verified fits | Failed fits out of 210 |
| --- | ---: | ---: | ---: |
| ladder_gamma | 29 | 105 | 0 |
| short_internal | 19 | 105 | 0 |
| short_internal | 7 | 105 | 0 |
| unequal_gamma | 19 | 105 | 0 |
| unequal_gamma | 7 | 105 | 0 |

Enumeration covers all binary topologies. Branch-length optimization is numerical,
using two initial edge lengths; this is not a proof of a continuous global optimum.

## Equal-budget comparisons

| Strategy | Completed workers | Six-tip reference matches | Median proposals | Median full fits | Median RF | Median seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| screened | 25/25 | 10/11 | 54 | 5 | 0.556 | 2.94 |
| audit | 25/25 | 10/11 | 54 | 11 | 0.556 | 3.34 |
| all | 25/25 | 10/11 | 54 | 40 | 0.556 | 6.13 |
| independent | 25/25 | 10/11 | 144 | 16 | 0.556 | 4.52 |
| perturb | 25/25 | 11/11 | 168 | 26 | 0.556 | 5.18 |

Full-neighbor versus screened, budget multiplier 1: {'tie': 14, 'loss': 11}.

Full-neighbor versus screened, budget multiplier 3: {'tie': 2, 'loss': 2}.

## Per-case likelihood gaps

Gaps below are to the best score observed among strategies for the same start and allowance,
not to a known global optimum. Negative values are not clamped in the raw reference comparisons.

| Tips/scenario/seed/start/budget | screened | audit | all | independent | perturb |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 / ladder_gamma / 29 / bionj / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 6 / ladder_gamma / 29 / random / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 6 / ladder_gamma / 29 / saved / 1 | 1.004 | 1.004 | 1.004 | 1.004 | 0.000 |
| 6 / short_internal / 7 / bionj / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 6 / short_internal / 7 / random / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 6 / short_internal / 19 / bionj / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 6 / short_internal / 19 / random / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 6 / unequal_gamma / 7 / bionj / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 6 / unequal_gamma / 7 / random / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 6 / unequal_gamma / 19 / bionj / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 6 / unequal_gamma / 19 / random / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 12 / ladder_gamma / 29 / bionj / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 12 / ladder_gamma / 29 / random / 1 | 1.595 | 1.595 | 19.887 | 1.050 | 0.000 |
| 12 / short_internal / 7 / bionj / 1 | 0.000 | 0.000 | 1.747 | 1.747 | 0.000 |
| 12 / short_internal / 7 / bionj / 3 | 0.000 | 0.000 | 0.000 | — | — |
| 12 / short_internal / 7 / random / 1 | 3.392 | 3.392 | 9.236 | 9.236 | 0.000 |
| 12 / short_internal / 7 / random / 3 | 0.000 | 0.000 | 1.006 | — | — |
| 12 / short_internal / 19 / bionj / 1 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| 12 / short_internal / 19 / random / 1 | 0.000 | 0.000 | 18.363 | 18.363 | 10.615 |
| 12 / unequal_gamma / 7 / bionj / 1 | 0.000 | 0.000 | 0.107 | 0.107 | 0.000 |
| 12 / unequal_gamma / 7 / bionj / 3 | 0.000 | 0.000 | 0.000 | — | — |
| 12 / unequal_gamma / 7 / random / 1 | 0.000 | 0.000 | 22.663 | 17.299 | 11.574 |
| 12 / unequal_gamma / 7 / random / 3 | 0.000 | 0.000 | 5.487 | — | — |
| 12 / unequal_gamma / 19 / bionj / 1 | 2.729 | 2.729 | 2.729 | 2.729 | 0.000 |
| 12 / unequal_gamma / 19 / random / 1 | 0.000 | 0.000 | 6.606 | 6.606 | 2.152 |
| 30 / short_internal / 7 / bionj / 1 | 1.409 | 1.409 | 2.179 | 1.684 | 0.000 |
| 30 / short_internal / 7 / random / 1 | 6.613 | 6.613 | 12.456 | 1.246 | 0.000 |
| 30 / unequal_gamma / 7 / bionj / 1 | 0.000 | 0.000 | 3.163 | 2.740 | 3.163 |
| 30 / unequal_gamma / 7 / random / 1 | 14.870 | 14.870 | 24.129 | 0.000 | 17.020 |

## Stopping and diagnostics

- screened: {'no_improving_nni': 20, 'max_evaluations': 9}
- audit: {'no_improving_refitted_nni': 20, 'max_evaluations': 9}
- all: {'no_improving_refitted_nni': 15, 'max_refits': 14}
- independent: {'no_improving_refitted_nni': 27, 'max_evaluations': 23}
- perturb: {'no_improving_refitted_nni': 39, 'max_evaluations': 36}

Independent six-tip screened-endpoint diagnoses: {'reference_matched': 10, 'inferior_nni_optimum': 1}.
See diagnoses.json for individual neighbor scores and branch-start checks.

Normalized RF to the generating tree is retained per run. A likelihood optimum
on a short simulated alignment need not recover the generating splits.
Repeated starts are search diagnostics, not statistical confidence estimates.

Worker failures or timeouts: 0. Raw JSON retains the full errors.

## Decision

Keep the public implementation and defaults unchanged. The full-neighbor
prototype won no matched comparisons and is retained only in this validation
directory. Its tests preserve a reproducible experiment, not a supported API.

The saved six-tip endpoint was 1.0044 log-likelihood units below the reference.
All six independently refitted neighbors were worse; two alternate branch
initializations confirmed the same conclusion. Perturbations reached the
reference, while the other tested strategies retained the inferior endpoint.

Next investigate adaptive continuation/restart allocation on held-out data.
Fixed allocations helped some larger cases and hurt others; these development
data do not justify a universal policy or a larger default budget.
