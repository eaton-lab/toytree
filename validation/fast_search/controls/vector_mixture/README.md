# Current control results

All four controls completed one full warm-up and five alternating measured
pairs. All 40 measured outputs passed independent NumPy rescoring, without
timeouts or inference errors. Production sources match the primary-panel snapshot.

| Control | ToyTree median (s) | phangorn median (s) | Ratio |
| --- | ---: | ---: | ---: |
| empirical-laurasiatherian | 0.4544 | 0.3520 | 1.291 |
| empirical-woodmouse | 0.1413 | 0.0740 | 1.909 |
| gtr-100-17-10000-sites | 35.1353 | 39.3210 | 0.894 |
| hky85-100-17-10000-sites | 9.6340 | 8.6740 | 1.111 |

All ToyTree scores are at least the phangorn scores within the existing
tolerance. The empirical cases have no RF-to-truth value because their
generating history is unknown.

The small woodmouse case remains slower in relative terms: roughly 0.14 s
versus 0.07 s. This is an explicit limit on any blanket speed claim. The
predeclared parity gate concerns the 100–500-tip primary panel, not all
possible small datasets or cold-start compilation. No control was omitted.

The saved R and ToyTree trees and parameters are available for reinspection.
The standard route was not retimed; its absent entries remain in the checker.
