# Inference consolidation and release assessment

1. Audit public exports and document supported versus experimental components.
   Preserve existing entry points and remove obsolete likelihood guidance.
2. Add a reproducible current-workflow validation matrix: new held-out simulated
   conditions (weak signal, missing data, composition and rate misspecification),
   a provenance-recorded empirical alignment if available, independent rescoring,
   topology diagnostics, completion/failure records and runtime. Link existing
   component references without treating them as current end-to-end evidence.
3. Add an explicit likelihood-search convenience workflow built from validated
   BIONJ/NJ, nonnegative initial length fitting and joint NNI search. Preserve
   component reports and clearly distinguish local completion from optimality.
4. Add likelihood-search bootstrap: independently rebuild and search every
   resample from the supplied model settings, including selected parameter fits.
   Record incomplete and failed replicates; exclude incomplete searches by
   default, with explicit inclusion allowed. Preserve draws and report the
   denominator. Map support without replacing the primary result.
5. Profile representative likelihood workloads. Benchmark a narrowly scoped
   optimization against its original implementation, retain only measured gains
   with differential likelihood/gradient checks. No compiled dependency or
   numerical tolerance change. Record costs and remaining bottlenecks.

Acceptance: component-equivalent workflows, reproducible bootstrap draws,
independent score/support checks, input ownership, explicit failure semantics,
no changes to legacy defaults, executed tutorials, documentation build and visual
review, complete inference and relevant core/distance/mod/rtree/io regressions.
Record gaps and unfinished benchmarks rather than calling them validated.
