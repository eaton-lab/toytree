# Recorded results

- legacy: 4/54 neighbor fits verified.
  Rejected-fit reason counts: {'derivative_disagreement': 50}.
- current: 54/54 neighbor fits verified.
  Rejected-fit reason counts: {}.

The 4 neighbors verified by both versions differ by at most 0 log-likelihood units on independent rescoring.

| Recovery case | Outcome | Log likelihood |
| --- | --- | ---: |
| initial60-legacy | rejected | — |
| initial60-current | verified | -26940.682444393486 |
| endpoint-refit-current | verified | -12680.287864624768 |
| 30-tip search, legacy | numerical_failure | -12680.459952789868 |
| 30-tip search, current | max_evaluations | -12227.013663152247 |

## Broader cases

These coverage-run timings include concurrent jobs; they are not benchmarks.

| Tips | Shape | Start | Outcome | Seconds |
| ---: | --- | --- | --- | ---: |
| 30 | balanced | correct topology | verified | 2.45 |
| 30 | balanced | random | verified | 2.78 |
| 30 | ladder | correct topology | verified | 72.68 |
| 30 | ladder | random | verified | 147.85 |
| 60 | balanced | correct topology | verified | 10.73 |
| 60 | balanced | random | verified | 10.71 |
| 60 | ladder | correct topology | timed out (300 s) | ≥300 |
| 60 | ladder | random | timed out (300 s) | ≥300 |
| 100 | balanced | correct topology | verified | 17.86 |
| 100 | balanced | random | verified | 24.06 |
| 100 | ladder | correct topology | timed out (300 s) | ≥300 |
| 100 | ladder | random | timed out (300 s) | ≥300 |

## Isolated performance measurements

Medians of three measured repetitions after one warm-up; fresh process per run.
All cases have 500 sites. RSS is median whole-process peak memory.
Failed fits are not treated as successful timing comparisons.

| Tips | Gamma | Version | Verified | Median seconds | Median peak MiB |
| ---: | --- | --- | ---: | ---: | ---: |
| 30 | False | legacy | 3/3 | 1.448 | 127.9 |
| 30 | False | current | 3/3 | 2.291 | 128.0 |
| 30 | True | legacy | 3/3 | 14.151 | 127.8 |
| 30 | True | current | 3/3 | 18.434 | 127.9 |
| 100 | False | legacy | 3/3 | 11.214 | 132.6 |
| 100 | False | current | 3/3 | 17.964 | 132.8 |
| 100 | True | legacy | 3/3 | 86.664 | 132.9 |
| 100 | True | current | 3/3 | 136.633 | 133.0 |

30 tips, gamma=False: runtime change +58.2%; likelihood evaluations 444 → 689; maximum rescored likelihood difference 0.


30 tips, gamma=True: runtime change +30.3%; likelihood evaluations 4456 → 6456; maximum rescored likelihood difference 0.


100 tips, gamma=False: runtime change +60.2%; likelihood evaluations 1246 → 2050; maximum rescored likelihood difference 0.


100 tips, gamma=True: runtime change +57.7%; likelihood evaluations 10428 → 16892; maximum rescored likelihood difference 0.

