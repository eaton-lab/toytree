# Guarded local flank scaling

Development prototype, not a relaxation of final fit verification. The current
candidate skips normalization only for a category whose four pendant
contributions are all at least 1e-16, whose smallest base frequency is at least
1e-16, and whose largest rate-scaled eigenvalue magnitude is at most 1e32.

For normalized nonnegative subtree messages and stochastic transitions, each
pair product is then at least 1e-32. The central transition preserves that lower
bound, and multiplication by the remaining pendant contribution gives at least
1e-48. This protects positive-state evaluation even when other side entries are
zero. Fragile categories use the original normalization. Zero edges normally
make this guard ineligible; they are not approximated or replaced.

The point evaluator retains cancellation and log-space fallbacks. The optimizer,
five-sweep schedule, whole-tree acceptance, and final independent certification
are unchanged. Skipping divisions changes floating-point rounding, so this is
not a bitwise-equivalence claim. Twelve boundary/mixture checks compare lengths
and independently measured likelihoods within existing numerical tolerances.

The local paired scan is about 20% faster for both constant and gamma rates.
Complete-search results are being recorded separately in complete.json. Local
speed alone is not evidence of complete-search speed or phangorn parity.

The completed five-case comparison has 30 measured searches. All completed,
recovered the generating topology, and passed independent NumPy rescoring. The
largest final-score difference is 5.83e-11. Median complete-search changes are
-3.1% (100 HKY), +2.7% (300 HKY), +7.7% (500 HKY), +1.6% (100 GTR+gamma), and
+3.2% (300 GTR+gamma), where positive means faster. This heterogeneous result
motivates retaining the prototype pending a stronger comparison; it is not yet
integrated into production.
