# Bounded topology-search recovery

This stage assesses search effectiveness after likelihood-fitting speed and
verification improvements. It distinguishes numerical branch fitting, topology
search, and recovery of the simulated generating history. No optimizer,
likelihood model, numerical threshold, or default search budget is changed.

## Development and testing plan

1. Enumerate all 105 binary unrooted six-tip topologies, fitting each from two
   independent branch-length initializations. Independently rescore every fit.
2. Compare screened first improvement, stalled-neighbor auditing, full-neighbor
   best improvement, two independent starts, and bounded perturbations under
   identical total proposal/full-fit allowances.
3. Include short internal branches, unequal terminal lengths, gamma site-rate
   variation, BIONJ starts, independent random starts, and a saved local optimum.
4. Diagnose budget exhaustion and numerical failures separately from screening
   misses, sensitivity to branch-length starts, and inferior local optima.
5. Retain an opt-in strategy only with evidence of a useful tradeoff; document
   actual work and limits rather than automatically changing defaults.

## Experimental strategy (not released)

The validation-only `experimental_sequence_search.py` adds
`search_sequence_tree(..., refit_all=True)` fully refits every evaluated neighbor
before choosing the best verified improvement in that round. Locally
nonimproving neighbors are included. Full fits run in descending local-score
order, retaining stable order for ties. Proposal and full-fit budgets still apply;
the initial fit and failed full fits consume the same allowance as before.
The best verified improvement survives an incomplete audit or a later fit failure.
Only a complete, nonimproving neighborhood certifies the returned endpoint.
A move found in a partial scan is eligible but is not a certified local optimum.

Within that prototype, `refit_all=False` retains the original first-improvement behavior.
`verify_neighbors=True` remains the cheaper option that audits only on a stall;
`refit_all=True` subsumes that final-neighborhood check. The public API is unchanged; `refit_all` is not a supported argument.
Neither strategy proves a
global optimum over topology or even over continuous branch lengths.

## Study design

The main matrix uses six and twelve taxa with seeds 7 and 19, and thirty taxa
with seed 7. Each has a 300-site short-internal-edge scenario and an unequal-edge
scenario with four gamma categories (alpha 0.5). Parameters remain fixed at their
generating values so topology-search behavior is not confounded with joint
substitution-parameter estimation. Starts are a nonnegative-refitted BIONJ tree
from p-distances and an independently sampled random tree. The deliberately
simple distance start is finite even when a corrected distance would saturate;
it is not a comparison of optimal distance-model selection.

A separate stress phase uses 200-site ladder/gamma cases at six and twelve taxa,
seed 29, and repeats the saved six-tip inferior endpoint. The saved dataset is
checked for exact agreement before reusing its endpoint.

Each dataset/start receives five strategies:

- Screened first improvement with no full-neighbor audit.
- Auditing on a stalled local scan.
- Best fully refitted neighbor in every round (`refit_all=True`).
- Two independently started audited searches, each with half the total budget.
- An audited initial run and two seeded three-step perturbations, each capped
  at one third of the total allowance (integer division can leave spare work).

Proposal/full-fit limits are 120/60 for six taxa, 180/80 for twelve, and 180/40
for thirty. Every individual run has at most 30 rounds and unchanged optimizer
settings. These are equal allowed budgets, not equal elapsed time: full fits
and proposals have variable costs. Actual consumption, runtime, failures, and
stopping reasons are saved. Two-start failures count as one attempted initial
fit and do not discard another verified result. Every worker is a fresh
single-threaded process with a five-minute cap; timed-out cases remain explicit.
Timings are diagnostic single runs, not repeated performance estimates.
The main matrix and the independent stress/expanded phases overlap on the host;
elapsed times are descriptive and must not be used to claim a speed advantage.
Matched allowances refer to proposal and full-fit counts, not equal CPU seconds.
The expanded phase repeats four twelve-tip conditions at three times both
allowances, comparing screened, stalled-audit, and full-neighbor strategies.

The exhaustive reference starts every edge at 0.03 and 0.3 on every topology.
It reports failed fits rather than treating optimizer success alone as an
answer. It is the best verified numerical fit over enumerated topologies and
these starts, not a mathematical certificate for continuous optimization.
A search beating this reference is evidence to improve the reference, not a
reason to clamp the gap or claim an impossible result. Likelihood gaps and
normalized RF to the generating tree are reported separately. Short/noisy
alignments need not favor the generating topology.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python validation/search_recovery/study.py run
python validation/search_recovery/study.py stress
python validation/search_recovery/study.py expanded
python validation/search_recovery/diagnose.py
python validation/search_recovery/summarize.py
python -m pytest tests/infer tests/core tests/distance tests/mod tests/rtree tests/io -q
```

The runner resumes saved JSON files. Move results aside to regenerate them.
Raw results retain failures and warnings. Source hashes and environment versions
are recorded separately. Study comparisons precede CPU-heavy regression runs.

## Validation and decision

See [RESULTS.md](RESULTS.md) for completed comparisons, diagnostic classifications,
and the resulting recommendation. Tests independently refit neighbors to check
best-move selection, enforce partial-work certification rules, retain improvements
after later failures, validate flags, and compare the default ordered history
against the frozen preceding implementation.

## Decision

Do not release the all-neighbor strategy or change defaults. It won none of the
25 standard-budget comparisons (14 ties, 11 losses), and none of the four
expanded-budget comparisons (two ties, two losses). Keep its implementation and
16 targeted tests here as a reproducible, rejected experiment.

All five exhaustive references fitted all 105 topologies from both initial
lengths successfully. Ten of eleven screened six-tip endpoints matched their
reference; independent neighbor refits confirmed the saved eleventh endpoint
was an inferior NNI optimum, not a missed improving neighbor. Perturbations
recovered the numerical reference in that case. Across larger cases, independent
starts and perturbations each helped some searches and hurt others when splitting
a fixed allowance. These results support inspecting completion and exploring
multiple starts, not a universal restart allocation.

The next targeted development stage should investigate adaptive allocation of
remaining work between continuation and restarts, with a held-out simulation
set. This study's seeds and budgets are development data. Require improvement
under matched work allowances without discarding verified results or relaxing
fit checks before adding another public strategy. More thorough neighbor fitting
alone did not address the main observed budget/local-optimum limitations.

## Completion checks

- Full inference, core, distance, modification, simulation, and I/O regressions:
  **2,797 passed, one intentionally skipped, one pre-existing unrelated failure**
  in `tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`
  (the time-tree page lacks the expected “Compatibility only” wording).
  See `regressions.log`. The 16 prototype/default-compatibility tests passed.
- All 137 search workers and five reference workers completed without worker
  errors/timeouts; all 1,050 reference fits passed independent rescoring.
  Completion of a worker does not imply completion of its bounded search.
- After moving the prototype out of production, one screened and one experimental
  run reproduced saved scores, topology, work counts, and stopping reasons exactly.
  The public search source matches the frozen preceding source byte for byte.
- Executed all 23 code cells of `infer-sequence-search.ipynb` and saved outputs,
  with no execution errors. The deliberately restricted search emits its expected
  warning. Republished the page and rebuilt documentation successfully.
- Inspected the stopping-reason table at desktop and 600-pixel widths, plus the
  regenerated comparison figure at narrow width. Prose and tables remain readable;
  long example code retains horizontal scrolling. Checked rendered study links
  against their repository paths; remote publication awaits the normal release.
- Ruff passed for the study scripts and new tests. `environment.json` and
  `source-hashes.json` record the execution environment and relevant source state.
