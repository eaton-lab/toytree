# Joint verification cache results

All 54 neighbor fits passed; maximum full-rescoring difference: 0.
All saved fitted branch lengths are identical to the full-pruning reference.
The 60-tip fit retains log likelihood -26940.682444393486.
The 30-tip search retains its tree, log likelihood -12227.013663152247,
and `max_evaluations` stopping reason. It remains incomplete.

## Complete-fit benchmarks

Medians of three fresh-process measurements after one warm-up; 500 sites.
Full means the preceding adaptive full-pruning verifier, not the old fixed-step checker.
Peak RSS covers the whole process. Complete fitting and independent rescoring are timed.

| Tips | Gamma | Full seconds | Cached seconds | Faster | Full MiB | Cached MiB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 30 | False | 1.981 | 0.806 | 59.3% | 127.3 | 128.1 |
| 30 | True | 18.194 | 8.951 | 50.8% | 127.5 | 132.8 |
| 100 | False | 17.990 | 1.821 | 89.9% | 132.7 | 139.2 |
| 100 | True | 135.898 | 18.438 | 86.4% | 132.5 | 156.1 |

All measured fits passed; both versions return identical fitted trees and
independently rescored likelihoods in these paired cases. Memory grows with
patterns and rate categories; these results are not a universal speed guarantee.
