# Held-out adaptive allocation results

72 searches; 4 exhaustive six-tip references.
Comparison margin 0.0001 is for reporting, not fitting or acceptance.
Each case has matched total proposal and full-fit allowances; actual
work differs. Times are single diagnostic runs, not speed benchmarks.
The fixed baseline uses one-third per-start caps; it is not the uncapped
default perturbation workflow.

| Policy | Successful workers | Median proposals | Median full fits | Median RF |
| --- | ---: | ---: | ---: | ---: |
| single | 23/24 | 144 | 10 | 0.667 |
| fixed | 23/24 | 180 | 15 | 0.667 |
| adaptive | 23/24 | 180 | 25 | 0.556 |

## Exhaustive reference coverage

| Scenario / seed | Topologies with a verified fit | Failed fits / 210 |
| --- | ---: | ---: |
| short_internal / 41 | 105 | 0 |
| short_internal / 53 | 105 | 0 |
| unequal_gamma / 41 | 105 | 0 |
| unequal_gamma / 53 | 105 | 0 |

## Matched score comparisons

Adaptive versus single: {'tie': 15, 'win': 6, 'failure': 1, 'loss': 2}.

Adaptive versus fixed: {'tie': 11, 'win': 10, 'failure': 1, 'loss': 2}.

| Tips/scenario/seed/start | Gain over single | Gain over fixed |
| --- | ---: | ---: |
| 6/short_internal/41/bionj | 0.0000 | 0.0000 |
| 6/short_internal/41/random | 0.0000 | 0.0000 |
| 6/short_internal/53/bionj | 0.0000 | 0.0000 |
| 6/short_internal/53/random | 0.0000 | 0.0000 |
| 6/unequal_gamma/41/bionj | 0.0000 | 0.0000 |
| 6/unequal_gamma/41/random | 0.0000 | 0.0000 |
| 6/unequal_gamma/53/bionj | 0.0000 | 0.0000 |
| 6/unequal_gamma/53/random | 0.0000 | 0.0000 |
| 12/short_internal/41/bionj | 0.0000 | 0.0000 |
| 12/short_internal/41/random | 11.2045 | 23.2292 |
| 12/short_internal/53/bionj | 0.0000 | 0.0000 |
| 12/short_internal/53/random | 0.0000 | 0.0000 |
| 12/unequal_gamma/41/bionj | -0.0000 | 0.0469 |
| 12/unequal_gamma/41/random | 0.7739 | 0.7739 |
| 12/unequal_gamma/53/bionj | 0.0000 | 3.8336 |
| 12/unequal_gamma/53/random | 0.2344 | 1.8665 |
| 30/short_internal/41/bionj | 0.2561 | 2.9916 |
| 30/short_internal/41/random | 0.2857 | 0.2494 |
| 30/short_internal/53/bionj | 0.0000 | 1.1825 |
| 30/unequal_gamma/41/bionj | 1.8238 | 2.8138 |
| 30/unequal_gamma/41/random | 0.0000 | -2.5264 |
| 30/unequal_gamma/53/bionj | -0.0375 | 2.1960 |
| 30/unequal_gamma/53/random | -6.6449 | -1.3509 |

## Completion and reference checks

- single: six-tip reference matches 8/8; selected result stops {'no_improving_refitted_nni': 13, 'max_evaluations': 10}.
- fixed: six-tip reference matches 8/8; selected result stops {'max_evaluations': 15, 'no_improving_refitted_nni': 8}.
- adaptive: six-tip reference matches 8/8; selected result stops {'max_evaluations': 14, 'no_improving_refitted_nni': 9}.

Exhaustive topology coverage uses two numerical branch starts and is not
a proof of a continuous global optimum. RF to the generating tree and
likelihood recovery answer different questions on noisy finite alignments.
All worker errors and timeouts remain in raw JSON. A successful worker can
return a budget-limited search. Raw chunks retain cap/continuation decisions.

Worker errors/timeouts: 3.

## Decision and limits

Retain adaptive allocation as an opt-in mode, with fixed allocation unchanged
by default. Among 23 fully comparable cases it improved on fixed allocation
10 times, tied 11, and lost twice. It improved on a single longer run six
times, tied 15, and lost twice. These are case counts, not independent
statistical trials: each simulated alignment has two starting trees.

The three failed workers are the same 30-tip short-internal seed-53 random
start. All three policies failed the initial fit's independent optimality
check, before an allocation decision. They are retained as a shared fitting
failure, not scored as ties or silently replaced by another initialization.
There were no recorded worker timeouts. The interrupted coordinator's unsaved
work was rerun with identical inputs, as documented in README.md.

Adaptive searches used a median 25 full fits versus 15 for fixed allocation.
Matched allowances are not equal actual work or CPU time. This is evidence
for an optional search-quality tradeoff, not a speed advantage or universal
topology recovery. All successful six-tip searches matched their numerical
reference; noisy larger cases retained poor or incomplete recovery in some runs.

The shipped implementation reproduces held-out prototype decisions and scores
in public-compatibility.json. It adds safe integer doubling and an exact-cap
completion-label correction without changing the decision policy.
