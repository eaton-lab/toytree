# Alternating topology and model-parameter search

`toytree.infer.search_sequence_tree_joint` adds a bounded orchestration layer over
`fit_sequence_tree` and `search_sequence_tree`. It does not introduce a new
pruning algorithm, substitution model, optimizer, or likelihood approximation.
Existing fixed-model search interfaces are unchanged.

## Contract and stopping rules

1. Normalize an owned copy to the binary unrooted search representation and fit
   lengths and selected parameters on the starting topology.
2. Search NNI relationships with the current fitted model and mixture fixed.
3. Refit selected parameters on the best verified topology and repeat if needed.

A tree/model/mixture combination is independently scored using full pruning
before it can replace the incumbent. Only gains exceeding `improvement_tol`
are accepted. NaN, infinite, or inconsistent reported scores are rejected.
An initial failure raises; a later numerical failure retains the last verified
pair. Programming errors are not swallowed. Inputs are unchanged. Internal
metadata and stems are removed as in the existing topology search; copied tip
features remain. Fully unknown columns are excluded from optimization and
restored at their original positions in all returned fit reports.

`max_evaluations` and `max_refits` are totals. Each public parameter-fitting
call counts as one full fit, including the initial and failed calls. Each
component topology search contributes its reported full-fit count, including
its initial fit. A fitting call can try multiple bounded optimizer starts;
these are not separate budget units. `max_rounds` is per topology stage and
`max_cycles` bounds search/refit cycles after the initial parameter fit.
The limits bound work, not wall time. A stage can consume the last fit budget
before parameter refinement; the returned best pair is still valid and the run
is incomplete. Remaining fit budget can refine a topology even after proposal
budget exhaustion.

`coordinate_stall` requires a completed fixed-model topology stage followed by
a parameter fit with no accepted improvement. This is a local procedural
stopping condition. Even `verify_neighbors=True` audits neighbors with model
parameters fixed: a neighbor that benefits only when its model parameters are
refitted can still be missed. No global optimality, support, confidence interval,
or model-family selection is claimed. Noncomplete stops report max_cycles,
max_evaluations, max_refits, or numerical_failure. Stage warnings remain in the
record even if subsequent stages eventually reach completion.

Selected parameters, bounds, gamma-shape semantics, and numerical checks are
inherited from the component fitter. Unselected parameters and category count
stay fixed. `full=True` retains the tree and its corresponding fitted model and
mixture, all parameter fits and topology searches, stage history, work counts,
and failures. A final fixed-model fit need not have undergone another selected-
parameter fit: inspect the history and `parameter_fits`, rather than assuming
that every candidate had the same fitting stages.

## Tests

`tests/infer/test_sequence_joint_search.py` covers:

- Independent replay of the public component calls, monotone accepted scores,
  unchanged source data, and independently owned returned tip features.
- Exact shared-budget accounting, zero cycles/rounds/proposals, exact-boundary
  completion, and incomplete topology stages that must not claim a stall.
- Initial and later failures, false/NaN/infinite reported improvements,
  programming-error propagation, and restoration of the last verified pair.
- Reordered taxa, partial-code policies, all-unknown padding, empty observations,
  drawing roots, cleared internal metadata, and default ToyTree return type.
- HKY85/F81/TN93/GTR selections, unchanged unselected parameters, fixed mixtures,
  gamma-shape updates, and rescoring with the returned model and mixture.

The component methods retain their existing external-reference, ancestral-state,
gradient, and numerical-optimality validation. This stage specifically checks
composition and stopping semantics; exhaustive comparisons below reuse the
existing fixed-topology fitter and do not independently prove its global optimum.

## Reproducible simulation study

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python validation/sequence_search/joint/study.py
```

The script uses fresh serial subprocesses, one numerical thread, a 180-second
case limit, and one measured run per case. Existing result files are reused;
use a separate checkout/output directory for fresh measurements. Software
versions are in `metadata.json`. Times are diagnostic observations, not repeated
performance estimates. Peak RSS includes imports and, for five tips, exhaustive
reference fits.

Nine prespecified cases use 500 simulated HKY85 sites, generating kappa 3 and
frequencies (0.3, 0.2, 0.2, 0.3). Seeds 17 and 29 use balanced and ladder histories,
respectively; shape and seed are confounded, not a factorial shape comparison.
Each alignment is either homogeneous or gamma with four categories and alpha
0.7. Starting topologies are independent random trees (seed+100), all lengths
0.1; starting HKY85 uses kappa 2 and equal frequencies. Gamma starts at alpha
1.5. Kappa, frequencies, and (in gamma cases) alpha are estimated. Controls are
five cycles, two rounds per topology stage, 200 proposals, 40 full fits, and
fixed-model neighbor auditing. These deliberately bounded runs do not establish
recommended defaults or accuracy for long alignments or large trees.

For each of the four five-tip cases, all 15 unrooted binary topologies are
enumerated through the public rearrangement API and independently fitted from
the same starting parameter values. All 60 reference fits succeeded. Alternating
results agree with the largest reference likelihood within 1.4e-11 and recover
the generating topology in those four cases. The small signed score gaps are
floating-point differences, not evidence that the enumeration is a mathematical
upper bound on all possible parameter optima.

| Tips | Seed | Sites model | Stop | Cycles | Proposals | Full fits | Normalized RF | Seconds |
| ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 5 | 17 | homogeneous | coordinate_stall | 3 | 20 | 18 | 0.000 | 0.79 |
| 5 | 17 | gamma | coordinate_stall | 3 | 20 | 18 | 0.000 | 3.29 |
| 5 | 29 | homogeneous | coordinate_stall | 3 | 20 | 18 | 0.000 | 0.86 |
| 5 | 29 | gamma | coordinate_stall | 2 | 12 | 11 | 0.000 | 2.38 |
| 10 | 17 | homogeneous | max_cycles | 5 | 140 | 21 | 0.143 | 4.18 |
| 10 | 17 | gamma | max_cycles | 5 | 140 | 21 | 0.143 | 15.94 |
| 10 | 29 | homogeneous | max_cycles | 5 | 140 | 34 | 0.143 | 6.01 |
| 10 | 29 | gamma | max_cycles | 5 | 140 | 21 | 0.286 | 23.72 |
| 30 | 17 | homogeneous | max_evaluations | 2 | 200 | 9 | 0.963 | 9.43 |


All nine cases returned verified results; none failed or timed out. The four
five-tip cases reached coordinate_stall. All four ten-tip cases reached the
five-cycle limit, and the thirty-tip case reached the proposal limit. Their
remaining topology errors are retained in the table. Gains in likelihood and
successful numerical fits do not guarantee topology recovery. Every final
score was independently recomputed; every accepted-score history was monotone,
and all total budgets were respected. Raw JSON records retain failures,
warnings, counts, estimates, histories, and the 15-topology reference scores.

## Regression and documentation checks

The complete inference, core, distance, modification/rooting, random-tree, and
I/O regression run reported **2,463 passed, one skipped, one known unrelated
failure** in 62.78 seconds. See `regressions.log`. The 43 new orchestration tests
are included. The failure is
`test_public_docs_have_scoped_statuses_without_selector_claims`, which expects
"Compatibility only" in the unrelated time-tree overview. The skip is the
intentionally disabled alien-tree module. Ruff passed for the new source,
tests, and study script.

The search and fitting tutorials were executed and saved, the documentation was
rebuilt, and the new example inspected at desktop and narrow widths. The
repository link in the tutorial becomes live when these local files are
published; the validation record itself is available in this checkout.

## Remaining limits

This is single-start alternating NNI search. Model parameters are not jointly
refitted for every candidate topology, and searches can remain in coordinate
optima or exhaust work limits. Additional starts or perturbations are not
silently introduced. A following development stage should study jointly
refitted neighbor audits and restart policies under matched total work limits
before expanding claims about topology search reliability.

## Optional joint-neighbor follow-up

The [joint-neighbor audit](../joint_audit/) now adds an opt-in check that jointly
refits selected parameters on every neighbor at a coordinate stall, with shared
budgets and explicit completion. The original default behavior is unchanged.
