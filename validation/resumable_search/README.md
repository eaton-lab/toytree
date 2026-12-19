# Resumable adaptive NNI search

## Behavior and scope

Opt-in adaptive continuation now retains a private in-memory search session.
The session owns the prepared observations, fixed model/mixture, initial fit,
directional cache, current neighborhood iterator, sorted improving candidates,
completed refits, and pending audit incumbent. A continuation does not refit the
initial tree, repeat completed proposals, or repeat completed candidate fits.
It consumes no random draws. Dropping a start closes the generator and releases
its cache. This is not a public checkpoint, serialization, or cross-call API.

A chunk pauses before the next charged operation. Finishing a pending round
is not charged as another round; proposal, full-fit, and round counts describe
new work in that chunk. Result histories are cumulative within a start. All
returned snapshots own their trees, fits, and history data. Later acceptance
cannot mutate an earlier report. Warnings already reported within a start are
not repeated just because a session resumes.

The default fixed policy and public `search_sequence_tree` remain unchanged.
Their partial-scan behavior is preserved. The private session uses the same
screening, candidate ordering, fitting, acceptance, and verification calculations,
but commits a scan/audit decision only after the entire neighborhood is evaluated.
Separate engines retain that compatibility; differential tests compare their
completed scans to guard against numerical or ordering drift.

This deliberately changes the adaptive allocator at allowance boundaries:

- Pending scans/audits receive growing continuation allowances even before any
  committed improvement. Otherwise a first chunk could abandon its unfinished
  decision without ever using retained state.
- At round boundaries, continuation still requires accepted moves and global
  improvement. Restart order and random draws are unchanged for the same sequence
  of restart decisions, but changed scheduling can change which restarts occur.
- All allowances remain bounded by remaining totals. Pending candidates are
  discarded if totals run out. A partial scan therefore can return an earlier
  incumbent than the existing public single search.
- `pending_work` is added to adaptive attempt rows. A completed continuation of
  the same best fit updates `best_result`/`best_attempt` completion reporting,
  without labelling an equal score a new improvement.

## Independent validation

`tests/infer/test_sequence_resume.py` compares fine-grained pauses (one proposal
and one full refit per chunk) against the existing uninterrupted public search
on 4-, 6-, and 8-tip simulations, with and without full-neighbor audits. Exact
agreement is required for ordered history, scores, topology, proposals, refits,
rounds, accepted moves, local likelihood work, and independent full-score checks.
Additional checks cover unknown columns, partial IUPAC observations, four-category
gamma mixtures, ownership of snapshots, zero remaining chunk allowances,
round-boundary continuation, injected local-fit and full-refit failures, and
single charging of failed work.

The adaptive scheduler tests retain budget, failure, deterministic restart,
large-integer, and frozen-default compatibility checks. They now replay retained
sessions, rather than asserting equivalence to the old restarting implementation.
A quartet round-boundary example reaches the same likelihood with one fewer
full fit (the continuation's former initial fit). Numerical acceptance criteria,
optimizer iteration limits, and full-fit failure handling are unchanged.

## Larger cases

`study.py` uses the earlier recovery generator for 6, 12, and 30 tips, with
short internal branches (seed 53) and unequal branches plus gamma rates (seed 41).
It uses random starts, including the previously failing 30-tip initial fit.
Each case runs with totals of 60 proposals, 20 full fits, and three rounds:

1. one-shot private session;
2. retained session with chunks of three proposals, two fits, and one new round;
3. the unchanged public search as a comparison.

All six one-shot/resumed pairs have exactly identical scores, topology, work,
stop reasons, and ordered histories. The resumed versions use 6–20 chunks.
The public search agrees on completed decisions. In the 30-tip short-internal
case it accepts a partial-scan candidate before stopping, scoring -4490.940681,
whereas both private-session variants retain -4493.632703 pending the remainder
of the scan. They use two full fits versus the public search's three. This is
an explicit policy difference, not evidence of universal accuracy improvement.

`results.json` preserves every outcome and history; `environment.json` records
versions and single-thread settings. One elapsed observation per case is
reported only diagnostically, without a speed claim. These are compatibility
and work-accounting checks, not a new held-out comparison of allocation policies.
The earlier `validation/adaptive_search` results remain historical and unchanged.

## Reproduction

From the repository root:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -m pytest tests/infer/test_sequence_resume.py tests/infer/test_sequence_adaptive_allocation.py -q

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python validation/resumable_search/study.py
```

The pre-change allocator is saved in `reference_adaptive.py`. This record does
not establish global branch-length or topology optimality. Retained directional
caches and cumulative per-chunk histories trade memory for avoiding repeated work.

## Completion checks

- Targeted continuation/scheduler suite: 35 passed, including 11 new session tests.
- Full inference plus core, distance, modification, simulation, and I/O regressions:
  **2,836 passed, one intentional skip, and one known unrelated failure** in
  150.77 seconds. The failure remains the time-tree wording assertion in
  `tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`;
  the alien-tree test remains intentionally skipped pending redesign.
- Ruff checks passed on changed production, tests, and study code.
- All 25 search tutorial code cells executed with no error outputs. The deliberate
  small-budget adaptive example reports 30 proposals and 12 full fits in four
  chunks, ending before the second perturbation starts. Its incomplete warning
  is expected and explained. The table includes newly consumed work and
  `pending_work`.
- Documentation rebuilt and the revised example/table inspected at 1280- and
  600-pixel widths. Narrow code, warning, and table blocks scroll horizontally.
  An explanatory prose sentence was republished afterward using the verified
  outputs. Changelog and public docstring describe the changed adaptive boundary
  behavior. Validation links target repository files when published; no remote
  publication was performed.
