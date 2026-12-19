# Joint-pruning results

Medians of three fresh-process fits after one warm-up; 500 sites.
Both versions include the preceding verification cache.

| Tips | Gamma | Before seconds | After seconds | Faster | Before MiB | After MiB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 30 | False | 0.814 | 0.561 | 31.0% | 128.1 | 128.1 |
| 30 | True | 9.017 | 6.247 | 30.7% | 132.6 | 132.7 |
| 100 | False | 1.836 | 1.287 | 29.9% | 139.2 | 138.2 |
| 100 | True | 18.202 | 11.714 | 35.6% | 156.5 | 156.3 |

All paired benchmark fits retain exact fitted trees, likelihoods,
projected gradients, and failed-start records.

Normalization alone: 12.802 s; both changes: 11.714 s.
Forward reuse saves a further 8.5% on this workload.

## Long, unbalanced cases

Single paired 2,000-site gamma fits, with a 300-second cap per process.
These are stress checks, not repeated speed estimates.

- 30 tips: 27.50 → 15.40 seconds; identical fitted tree and likelihood.
- 60 tips: 125.04 → 66.97 seconds; identical fitted tree and likelihood.

## Previously timed-out fits

Exact seed-29 replays of the earlier 60-tip, 2,000-site gamma cases.
These are fixed-topology fits; no topology-search claim is implied.

- Random-topology start False: passed in 60.15 seconds.
- Random-topology start True: passed in 111.00 seconds.

Unsuccessful or capped cases are not evidence of convergence.
Peak process memory includes the independent verification cache, so it
need not increase by the temporary forward-cache allocation.
These measurements do not establish global optimality or universal scaling.
