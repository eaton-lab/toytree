# Adaptive continuation and perturbation allocation

## Frozen design before held-out evaluation

Start with one third of the proposal and full-fit allowances (two perturbations).
Continue a capped chunk only if it accepts topology moves AND improves the global
incumbent; double both caps for that continuation. Otherwise perturb the best
verified tree, resetting the caps. Completion, numerical failure, and a merely
improved initial branch fit do not trigger continuation. Every repeated initial
fit consumes allowance. Partial scans are repeated rather than resumed; their
cost is explicit. Random draws occur only for perturbations.

Compare against a single audited search using the entire allowance, and the
existing perturbation method with fixed one-third caps. Use identical total
allowances, numerical settings, starts, perturbation seeds, and fixed models.
No thresholds or optimizer settings change. Per-chunk round limit is 30.
Retain best verified results across failures and enforce both total caps.

Held-out seeds 41 and 53 were not used in search_recovery. Test six, twelve, and
thirty taxa, short-internal and unequal-gamma scenarios, BIONJ and random starts,
300 sites. Use the preceding study's generator and budgets: 120/60, 180/80,
180/40 proposals/full fits. Fit all 105 six-tip topologies from two length starts.
Run one fresh single-threaded process per case, capped at 300 seconds. Runtime
is diagnostic, not a replicated speed benchmark. Report all failures, stopping
reasons, score differences, topology recovery, and actual work. Do not retune on
these held-out results. A useful opt-in tradeoff requires gains over fixed
allocation and explicit comparison with spending all work on one start.

The prototype initially lives only in this validation directory. Public API
integration is conditional on demonstrated benefits; default behavior will stay
unchanged. Tests cover continuation/restart decisions, exact budget accounting,
independent rescores, deterministic walks, failure preservation, and completeness.

## Public integration

The opt-in interface is
`search_sequence_tree_perturb(..., allocation="adaptive")`; the default remains
`allocation="fixed"`. Adaptive mode derives its initial shares from the total
budgets and number of requested starts. It rejects explicit fixed per-attempt
caps, rather than silently growing past a caller's stated maximum.

`attempts` has one row per chunk, adding `start`, `kind`, and
`continue_eligible`. `best_attempt` indexes chunks. Final chunks determine
completion of each requested start; intermediate capped chunks do not invalidate
a later complete check. The selected best result keeps its own verification
flags. No new optimality or confidence claim is made. An incomplete audit with
no accepted topology moves does not earn continuation, even if work remains.

The shipped scheduler retains the frozen decision policy. It additionally uses
Python integers for safe doubling of large NumPy integer allowances and reports
`attempts_finished` when the final requested check completes exactly at the
total cap. Neither change alters which fits or moves are attempted. Tests compare
against the frozen policy and the preceding fixed allocator. Independent replay
reconstructs candidates and repeats component fits outside the scheduler.

## Reproduction

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python validation/adaptive_search/study.py run
# Optionally limit this invocation to two new workers; saved workers are skipped.
python validation/adaptive_search/study.py run 2
python validation/adaptive_search/summarize.py
python validation/adaptive_search/validate_public.py
python -m pytest tests/infer tests/core tests/distance tests/mod tests/rtree tests/io -q
```

The long-running coordinator was interrupted after 67 saved workers, before
saving the next outcome. Remaining work was resumed in bounded batches. No saved
result was replaced and the frozen policy hash was unchanged. Brief targeted
tests and tutorial execution overlapped the study; runtimes are descriptive,
not measurements of a speed advantage. The full regression suite follows it.

## Decision

See [RESULTS.md](RESULTS.md) for all comparisons. Release the optional adaptive
allocation mode; preserve fixed allocation as the default. Adaptive won/tied/lost
10/11/2 against fixed allocation and 6/15/2 against one longer run among 23
comparable cases. Here fixed means the tested one-third per-start caps, not
the uncapped default perturbation workflow. The remaining case failed the initial fit's independent
optimality check under all three policies. All 840 reference fits completed,
and all successful six-tip searches matched their numerical references.

The policy uses more full fits (median 25 versus fixed allocation's 15), despite
matching allowed totals. This is not a speed claim. It sometimes abandons an
incomplete audit or spends work continuing where a restart would help. Controls
remain user-selected; defaults and scientific acceptance tolerances are unchanged.
These seeds now belong to the validation set and should not be reused as held-out
acceptance data when tuning another scheduling policy.

`public-compatibility.json` records exact score and decision agreement for two
held-out integrations, including a twelve-tip case with substantial gains.
`environment.json` and `source-hashes.json` identify the relevant runtime and
source files. The prototype policy's frozen hash is checked on every resumed run.

## Completion checks

- **2,821 passed, one intentionally skipped, one pre-existing unrelated failure**
  across inference, core, distance, modification, simulation, and I/O tests.
  The failure remains
  `tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`
  (expected “Compatibility only” wording in the time-tree documentation).
  See `regressions.log`. All 24 new adaptive-allocation tests passed.
- All 76 worker outcomes are saved: 72 searches and four exhaustive references.
  There are 69 successful search workers, three shared initial-fit rejections,
  and no recorded worker timeouts. All 840 reference branch fits succeeded.
- Frozen/public integration reproduced exact scores, topology, allocation
  decisions, proposals, and fit counts in the selected held-out checks.
- Executed and saved all 25 tutorial code cells without execution errors, then
  republished later prose-only clarifications using those verified outputs.
  The deliberately small adaptive example emits its expected incomplete-search
  warning; its displayed allocations match the explanation.
- Rebuilt documentation successfully and inspected the adaptive table, code,
  warning, and explanatory text at 1280- and 600-pixel widths. Long code and the
  table use horizontal scrolling at narrow widths. Browser overrides were reset.
- Ruff passed for production changes, tests, and study scripts. The frozen
  policy hash remained unchanged through resumption and integration.
