# Hot coordinate evaluations with unchanged boundary fallback

Development record only. Public documentation remains on hold until the parity
goal is met. This optimization is integrated; parity is not yet established.

The ordinary spectral evaluation now delegates the entire evaluation to the
existing positive-state implementation when cancellation requires it. Moving the
rare fallback out of the compiled pattern loop improves ordinary execution. A
single-category path avoids unnecessary category bookkeeping. The Newton solver,
its tolerances, and extreme-rate fallback are unchanged. No fast-math flags or
new dependencies were introduced.

`complete.py` alternates the frozen reference and candidate in one process,
with a full warm-up and three measured pairs, one thread, and CPU affinity 2.
`summary.json` records median complete-search reductions of 14.7%, 11.9%, and
13.1% for 100/300/500-tip HKY, and 7.3% and 8.2% for 100/300-tip GTR+gamma.
All 30 measured searches completed, recovered the generating topology, matched
final likelihoods exactly, and passed independent NumPy rescoring. These paired
measurements are not a current comparison with phangorn.

The separate invariant-rate local control was approximately 3% slower. Retaining
this tradeoff is justified by the measured complete-search gains; broader
mixture controls remain part of acceptance. Nineteen point tests and twelve
refinement tests check boundary cases and unchanged solver decisions.

The integrated regression run passed 3,669 tests, with one skip and one excluded
preexisting public-documentation assertion. Fifteen additional development-only
compiled-verification tests initially failed because Numba rejects `finfo(float)`;
using `finfo(np.float64)` fixed all fifteen in a separate rerun. No production
failure was observed in that run. Full validation will be repeated after the
next integration.
