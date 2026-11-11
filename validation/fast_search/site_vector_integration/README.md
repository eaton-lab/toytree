# Integrated four-site coordinate calculations

The single-rate local coordinate optimizer now evaluates four independent sites
with portable LLVM vectors. A contiguous state-by-site coefficient copy is
prepared once per coordinate. Site totals and state arithmetic retain their
original order, as do branch proposals, tolerances, counts and fallback paths.
Gamma/multicategory evaluation is unchanged.

The source-bound development comparison is in `../local_point_comparison/`.
Eighty-one focused tests pass after integration. A frozen preceding coordinate
kernel and local driver provide the differential baseline; imported-helper
changes cannot silently turn this baseline into the candidate.

The integrated second-seed panel (`results/summary.json`) contains 24 measured
outputs: three alternating pairs after a warm-up on HKY100/300/500 and GTR100.
All trees, fitted parameters and scores match the frozen preceding code exactly,
and every output passes independent NumPy rescoring. HKY median runtime savings
are 1.8%, 1.1% and 2.7%; GTR is 0.2% slower, effectively neutral at this scale.
Together with the prototype comparisons, 75 measured complete-search outputs
preserve the numerical results. Keep the earlier noisy 300-tip result visible.

Broad regressions passed 4,217 tests in 322.16 seconds, with one existing
alien-tree skip, the existing public-documentation status test deselected under
the documentation hold, and four expected warnings. See `regressions.log`.
Ruff passes for both production files and the two new test files.

Only the optional compiled fast local-refinement route uses this change;
the default NumPy route and multicategory coordinate arithmetic are unchanged.
No search threshold, optimizer tolerance, coordinate schedule or certificate is
relaxed. Compilation and startup are excluded from these warm measurements.
Source archives and hashes bind the comparisons to the tested implementation.
The final source audit found concurrent docstring-only edits in the bootstrap
and ML-workflow modules; their executable ASTs match the snapshots. Those edits
were preserved; see `post-validation-source-audit.json`.

The next investigation is zero-aware flank rescaling; no such change is adopted
in this stage. A refreshed matched phangorn comparison remains outstanding.
The existing parity acceptance file describes an earlier implementation and
practical thresholds; it does not prove strict parity for this new goal.
No public docs are changed.

Follow-up: the zero-aware scaling candidate was tested and rejected for lack of
measured benefit (`../zero_aware_local/`). The refreshed matched comparison is
saved in `../final_pass/`: all HKY and 100/300-tip GTR cases finished and passed
independent checks. The larger GTR cases remain incomplete after the requested
pause. No benchmark is running; strict parity remains unmet.
