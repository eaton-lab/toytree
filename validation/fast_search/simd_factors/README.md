# Explicit four-state flank projection

Development prototype. LLVM vectors calculate the four eigen projections
in parallel, preserving each projection's scalar multiply/add order. It retains
all guarded normalization, Newton steps, and fallback behavior from the current
local kernel. No relaxed arithmetic flags or architecture-specific instructions
are used; array accesses require only ordinary double alignment.

Boundary and independent score tests plus a signed dense projection test precede
benchmarks. Production is unchanged. A local-kernel gain alone is insufficient:
complete inference and quality comparisons remain required before adoption.

## Measured status

Thirteen tests passed, including exact signed projection and local refinement comparisons. Local-refinement medians are in summary.json; no complete-search adoption is justified by these measurements.
