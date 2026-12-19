# Frozen search-strategy comparison

Freeze before inspecting outcomes. No changes to production search, tolerances,
allocation policy, or settings in response to these data.

- Taxa: 6, 30, 60, 100.
- Two difficult generating cases per size: short internal edges, seed 73;
  unequal edges with four-category gamma rates, seed 97. These seeds were not
  used in the preceding recovery/adaptive studies. Reuse that study's documented
  generator and 300-site JC69 observations, supplying the true fixed rate mixture.
- Starting trees: nonnegative-refitted BIONJ and seeded random topology.
- Strategies: one long audited search; fixed thirds with two perturbations;
  resumable adaptive allocation with two perturbations. Three NNI perturbation
  steps; random seed = simulation seed + 300. At most 30 rounds per chunk/start.
- Total proposal/full-fit budgets: 120/60, 180/40, 360/60, 600/80 at the four sizes.
  Fixed allocation receives one third of each budget per start. It is **not**
  the uncapped default fixed allocator.
- Work-budget runs: one fresh worker per case/strategy, capped at 120 seconds
  of search time. Preserve verified incumbents on interruption and mark unfinished.
- Elapsed-budget runs: three fresh repetitions, common search-time ceilings of
  1, 2, 3, and 5 seconds respectively, over the same frozen work limits. These
  compare a common time ceiling AND common work ceilings, not unrestricted
  time-only optimization. A method can finish before its time allowance.
- Rotate strategy order deterministically between repetitions/cases. Workers
  run sequentially with numerical library threads set to one. Imports, input
  generation, independent rescoring, and report serialization are outside the
  measured search interval. Peak RSS is the fresh process high-water mark at
  search exit; baseline RSS is also recorded. It is not a precise incremental
  memory allocation measurement.
- Validation-only POSIX timer interrupts search. Capture only search incumbents,
  including a suspended session's incumbent; never pending audit candidates or
  an optimizer trial. Independently rescore after stopping. If no verified fit
  exists, report no incumbent. Deadline interruptions are not convergence.
  A separate 150-second subprocess guard records unexpected overruns.
- Exhaustive references: all 105 six-tip unrooted topologies, two initial branch
  lengths (.03, .3), independent rescoring. Preserve failed fits. These are
  numerical references, not a proof of global branch-length optimization.
- Save scores, normalized RF to generating truth, work (including in-flight
  attempts), completion/failure reasons, restart/continuation progress, timing,
  peak RSS, all six-tip reference fits, software versions, and source hashes.
- Paired comparisons use a 1e-4 reporting margin; no fitting tolerance changes.
  Report no-incumbent runs, initial-fit failures, incomplete audits, and missing
  pairs explicitly. Distinguish likelihood optimization from truth recovery.
- Settings are not tuned from these outcomes. Defaults remain unchanged pending
  evidence. Record observed bottlenecks and recommend the next development stage.
