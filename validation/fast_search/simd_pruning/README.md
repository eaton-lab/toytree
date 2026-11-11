# Explicit four-state vector pruning experiment

Development prototype. The optional Numba path emits portable LLVM four-double
vectors for each transition dot product and parent product. It retains the
existing summation order, scaling thresholds, and fragile-value fallback;
no fast-math flags or processor-specific instructions are requested. Loads
and stores declare only eight-byte alignment. Production is unchanged.

This tests whether explicit state vectorization helps where automatic loop
reordering did not. Boundary, mixture, gradient, complete-fit and complete-search
checks are required before considering adoption. Compile overhead is excluded
from warmed timings and must be recorded separately.

## Measured status

Twenty-one boundary/gradient checks passed. Full-evaluation microbenchmarks reduced likelihood-only time 31–36% and likelihood-plus-gradient time 9–15%. Complete-search measurements are pending; no adoption yet.

## Complete-search checks

One warm-up and three alternating measured pairs on four cases (24 measured outputs) completed with independent NumPy scores, identical baseline/candidate final likelihoods, and RF zero from the generating tree. Savings ranged from 3.7% (500-tip GTR) to 12.6% (300-tip HKY). See complete-summary.json. These paired tests justify integration but do not establish parity; fresh phangorn comparisons and broader quality controls remain required.
