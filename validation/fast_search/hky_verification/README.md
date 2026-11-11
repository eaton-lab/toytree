# Single-rate compiled verification: not retained

The candidate preserved exact bounded-stencil reports, evaluation counts,
precision fallback, model restoration, and full-fit results (29 tests passed).
Instrumentation confirmed 1203 accepted compiled calls during a 300-tip search
including its small warm-up. The path was actually exercised.

Nevertheless, full-search medians changed by -0.7%, +0.6%, and -0.7% at 100,
300, and 500 HKY tips. The GTR control was neutral. All scores were identical.
This does not demonstrate a useful runtime benefit, so the production changes
and their production-only tests were removed. The source snapshot, archived
tests, experiment scripts, and results retain the evidence for reproduction.
The added kernel is also archived as `results/_sequence_verification_numba.py`.

Reproduction requires the source snapshot in `results/implementation.zip`;
the current production code intentionally does not expose this candidate.
