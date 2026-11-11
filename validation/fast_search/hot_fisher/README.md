# Pending Fisher-step reevaluation

Prepared but not run. Reevaluate bounded log-edge Fisher steps using the current
single-rate/common-scale point evaluator and guarded flank preparation. The older
Fisher experiment predates these kernel improvements. This separates current
point-evaluation cost from the choice of local step. Only proposal refinement is
experimental; full fitting and final independent certificates stay unchanged.
The local step schedule differs and therefore requires explicit proposal-quality,
complete-search and recovery checks. No production integration or speed claim.
