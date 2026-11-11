# Pattern-specific scaling (rejected)

Confines fragile-value fallback to affected patterns, restarting that parent for
those patterns and preserving independent scales. Nine large-tree gradient checks
pass against NumPy for balanced, ladder, and star inputs across short/long lengths.

`check_and_time.json` and `summary.json` compare full evaluations with the accepted
compiled backend. The changed loop order and extra per-pattern branching outweigh
saved normalization work: representative mixture gradients are substantially
slower. Not adopted; no complete-search claim follows from this prototype.
