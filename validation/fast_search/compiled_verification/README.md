# Compiled finite-difference verification experiment

The development-only kernel executes the same bounded finite-difference stencil,
step-halving schedule, stopping criteria and roundoff check as the Python
implementation. Fifteen boundary/mixture tests compare every report field
exactly. A Numba-incompatible `finfo(float)` expression was corrected to
`finfo(np.float64)` before timing.

`benchmark.json` contains a warm-up and five alternating measured pairs. At
100/300-tip HKY, verification itself is about 19% faster; at 100-tip GTR+gamma
it is about 5% faster. The same file separately measures cache construction
(65–71% faster), an independent optimization described in `../compiled_edge_cache`.

This finite-difference loop is not integrated. Integration would also need to
preserve charged evaluation counts, the precision-error fallback for invalid
transition matrices, and model restoration after parameter probes. Its small
absolute saving does not currently justify prioritizing it over the remaining
local-likelihood costs. Verification requirements and public behavior are unchanged.
