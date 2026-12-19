# Final speed pass: paused at user request

The user asked to pause soon after finishing this task. HKY checks are complete;
the extended comparison was intentionally stopped rather than spending about
twenty more minutes on the two 500-tip GTR cases. No benchmark or audit is
running. Wait for the user to resume before further development or timing.

The one-to-one edge mapping and integrated four-site coordinate calculation
reduce repeated work without changing scalar sums, optimizer rules, or
verification. See `hky_index_mapping/` and `site_vector_integration/`. The latter
has 75 exact complete-search outputs, including an initially noisy 300-tip panel
and its confirmation. Broad regressions: 4,217 passed, one existing skip, and
one documentation-related deselection.

The zero-aware flank scaling candidate has now been tested with a frozen
reference and fresh caches. All 39 correctness checks pass, but local timing
was 0.2% slower for constant rates and 0.5% slower for gamma rates. It is not
adopted. See `zero_aware_local/README.md`; historical cached timings are not
evidence of a current speed gain.

The saved matched phangorn comparison is in `final_pass/primary/`, with
source/input provenance in `final_pass/runtime-provenance.json`. It uses 12
datasets and five measured pairs after one warm-up, fresh processes, a fixed
CPU, and single-threaded numerical libraries. Ten cases are fully paired;
101 completed outputs passed independent likelihood and topology checks.
Every completed pair has the same topology as phangorn and no lower likelihood.
HKY medians remain 3.0–38.2% slower. See `final_pass/README.md` and
`final_pass/pause-summary.json` for results, limits, and resume instructions.
Session 22228 exited with code 130 at the intentional stop; the audit then
finished successfully. The saved driver log is `final_pass/primary/driver.log`.

If resumed, finish manifest indices 10 and 11 against the same frozen source.
Preserve the already completed measurements and rerun the audit after timing.
Do not combine altered production code with this unfinished panel. Later
optimization should address the remaining HKY work, with empirical and
difficult-recovery controls before accepting any search-policy change.

Strict parity has not been established. The historical `parity-acceptance.json`
met practical thresholds (1.20 geometric mean, 1.50 maximum ratio); keep those
results intact and separate from the current stricter objective. Empirical,
long-alignment, and difficult-recovery controls would also need fresh runs
before completing that objective. Public docs remain on hold.
