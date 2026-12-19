# Rejected observed-curvature preconditioner

2026-10-12. Estimate per-coordinate curvature from cached branch probes and
full model-parameter probes, then change variable scaling before L-BFGS-B.
Objective, feasible domain, solver tolerances, and independent derivative
verification are unchanged. Three alternating measured pairs follow one warm-up,
using a fresh isolated Numba cache, CPU 2, and one thread.

All fits pass existing verification and independent likelihood checks, but the
candidate is slower on all three cases; it often increases optimizer iterations.
**Not adopted.** See raw solver reports and summary.json. Experimental cached
curvature probes are not included in the existing solver's reported evaluation
counter, so those counters must not be interpreted as total experiment work.
