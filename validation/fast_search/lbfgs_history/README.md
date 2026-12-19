# Joint optimizer history experiment

Increasing L-BFGS history retains more curvature information without changing
bounds, objective, convergence thresholds, starts, or independent certification.
This tests history sizes 10 (SciPy default), 30, and 50 with three alternating
measured repetitions after warm-up, one thread, CPU 2.

| Initial fixed-topology joint fit | History 10 | History 30 | History 50 |
| --- | ---: | ---: | ---: |
| 100 HKY | 0.5537 s / 20 iterations | 0.5019 s / 18 | 0.4999 s / 18 |
| 500 HKY | 4.4016 s / 30 | 3.7889 s / 23 | 3.6844 s / 23 |
| 100 GTR+Gamma | 4.5155 s / 40 | 3.9722 s / 31 | 4.0309 s / 31 |

All fits passed the unchanged verification and independent NumPy rescoring.
Across history choices, final likelihood ranges are at most 1.11e-9. Thirty
retained pairs give the same iteration reductions as fifty with smaller storage;
complete-search validation of thirty is in progress. No production change yet.

These are ToyTree-only fit measurements, not complete-search comparisons with
phangorn. Warm-up includes compilation and is excluded. The source archive binds
this experiment to the pre-change implementation.
