# Reuse an unchanged verified joint fit

After a complete topology scan leaves the latest certified joint fit selected,
`TOYTREE_JOINT_STARTS=first_verified` now makes an independent copy and checks its
whole-tree likelihood again instead of optimizing the same input again. The
history status `reused_verified` consumes zero additional refits and retains the
original solver certificate. Incomplete scans and uncertified fits are ineligible.
Default all-starts behavior is unchanged: a neutral restart from updated branch
lengths could reach another optimum. Numerical tolerances remain unchanged. Reuse needs no spare refit allowance;
actual additional fits and audits still obey the existing budget.

Five alternating paired measurements after two warm-ups, single BLAS threads:

| Empirical HKY search | Before | Reuse | Reduction |
| --- | ---: | ---: | ---: |
| Woodmouse | 0.1748 s | 0.1546 s | 11.6% |
| Mammals | 0.8789 s | 0.8235 s | 6.3% |

All other opt-in accelerators were enabled identically. Timers include internal
verification, exclude external rescoring, and run without concurrent tests.
The previous adaptive-scaling study's phangorn 2.12.1 medians were 0.043 and
0.251 seconds. Relative to those **previously measured**, matched-input/model
references, remaining ratios are 3.59 and 3.28. R was not retimed in this study.
Optimizer and stopping policies differ; this does not establish equivalent work.

Saved matched 30/100-tip, 1,000-site inputs gave 0.7184→0.6703 and
2.6839→2.5031 seconds (6.7% each), with one warm-up and three paired repetitions.
Each saved seven fits before and six after, with unchanged topology, complete
coordinate-stall termination, and no errors. Empirical results also save one fit.
Neither scan completion nor these experiments certify a global optimum.

`check.py` independently rescores all 20 empirical ToyTree endpoints and six
previously saved R endpoints using frozen NumPy pruning, at absolute tolerance
1e-7. `scaling.py` independently rescores its 12 measured endpoints; `check.py`
compares their topologies, scores, status and work counts. All checks passed.
Tests cover ownership, actual work accounting, default-policy exclusion,
incomplete scans, missing certificates and deliberately corrupted reuse scores.

Reproduce serially with single-threaded BLAS: run modules
`validation.verified_fit_reuse.final_benchmark`, `.scaling`, then `.check`.
`reference.py` freezes the pre-change search. Prototype timings are retained
separately and are not the headline results. Versions and hashes are in
`environment.json`; test and documentation outcomes are recorded separately.

The broad accelerated regression selection passed 2,772 tests (one skip),
before the final zero-cost budget-boundary correction. The final first-verified
selection passed 73 tests, including exact completion budgets. Ordinal failure
injections explicitly use the default schedule; reuse has its own corruption
and failure tests. Prose-only documentation was published, built, and checked
in generated HTML; no live browser inspection was performed.
