# Complete search strategy comparison

This study compares one long audited search, fixed-third restart allocation,
and resumable adaptive allocation after retained-state continuation was added.
It changes no production algorithm, default, numerical threshold, or public API.
The [frozen plan](PLAN.md) and `frozen.json` specify every case and source hash
before outcomes were inspected. Seeds 73 and 97 were not used in the preceding
recovery and adaptive allocation studies.

## Interpretation

There are eight simulated alignments, each analyzed from BIONJ and random starts.
Sizes are 6, 30, 60, and 100 tips with 300 sites. Short internal branches or
unequal edges plus four-category gamma rates make inference difficult. The true
fixed JC69 model/rate mixture is supplied; misspecified models and estimated
substitution parameters are outside this comparison. Different starts and three
elapsed-time repetitions reuse observations; they are not independent datasets.

Fixed allocation means two perturbations with one third of each work budget per
start. It is not the public function's uncapped default fixed allocator.
The adaptive strategy includes the new pending-scan/audit continuation policy.
Proposals and full fits have unequal cost. Thus the study includes common elapsed
time ceilings as well as common proposal/full-fit limits. Time-ceiling runs also
retain the frozen work ceilings: these are not unlimited-work time-only searches.

All workers are fresh single-threaded processes, run sequentially. Elapsed search
time excludes imports, simulation, initial BIONJ/distance fitting, post-search
independent rescoring, and file writing. This measures the search stage, not an
end-to-end pipeline. Fresh-process peak RSS includes imports and input preparation;
its baseline is recorded and it cannot be interpreted as precise incremental
search memory. Timings are not CPU-pinned and can vary with host activity.

## Deadline handling

The public API has no elapsed-time stop control. The validation-only harness
uses a POSIX timer and an exception outside the numerical-error hierarchy to stop
work. It records an in-flight proposal or full fit as attempted work. Initial-fit
interruption without an incumbent is explicit; it is not assigned the starting
tree's unoptimized likelihood.

At interruption, the harness reads only the `best` state of the search engines
and a suspended retained session. It excludes local proposals, optimizer trial
points, and the pending audit winner. Any retained incumbent is independently
rescored with complete pruning after the timer is disabled. Completion is always
false after a deadline. All wrappers, signal handlers, and timers are restored.
Tests deliver a deadline during a proposal or initial fit to check these rules
without timing-sensitive test assertions.

Scores from returned and interrupted searches are recorded separately from
completion. A deadline incumbent is useful evidence about achieved likelihood,
not a converged endpoint. Failed or missing outcomes remain in the comparison.
The production methods do not gain a public timeout/checkpoint API from this study.

## References and reporting

For each six-tip alignment, all 105 unrooted binary topologies are enumerated,
with two starting branch lengths and independent rescoring: 420 total fits.
This is an exhaustive topology enumeration with numerical continuous fitting,
not a proof of global optimization over branch lengths.

`RESULTS.md` and `summary.json` summarize worker records. Likelihood comparisons
use a 1e-4 reporting margin without changing fitting thresholds. RF compares each
estimated topology with the generating topology; higher observed likelihood need
not mean lower RF for finite simulated data. Per-dataset elapsed comparisons use
the median available score, with the number of available repetitions retained.
No score is fabricated for a missing incumbent.

## Work-budget findings

All 48 work-budget searches returned an independently rescored tree before the
120-second ceiling. At six tips every strategy completed its local checks; at
30–100 tips every run exhausted a work budget (34 proposal limits and two
full-fit limits). The larger results therefore
compare unfinished searches, not verified local optima.

| Adaptive compared with | Higher likelihood | Tied likelihood | Lower likelihood | Lower RF | Tied RF | Higher RF |
|---|---:|---:|---:|---:|---:|---:|
| Fixed thirds | 6 | 6 | 4 | 1 | 15 | 0 |
| One long search | 3 | 3 | 10 | 0 | 10 | 6 |

Each row contains 16 dataset/start pairs drawn from eight alignments. The two
starts are not independent simulations. Adaptive allocation is not uniformly
better, and better likelihood does not necessarily improve topology recovery.
Both restart strategies matched the numerical six-tip reference from all four
starts; the single search matched it from one. This supports retaining restarts
as an option, without making adaptive allocation the default.

At 100 tips, median search times across four cases were 35.3 seconds for single,
64.0 for fixed thirds, and 31.7 for adaptive allocation. Median process peaks
were 159.2, 192.1, and 158.7 MiB respectively. These workload-specific summaries
combine different generating cases; they are not universal speedup estimates.
Equal proposal/full-fit ceilings do not imply equal consumed work or equal cost.

Fixed thirds started all three attempts in every work case. Adaptive allocation
started all three only at six tips; at 30–100 tips it exhausted a work budget
continuing the initial start. Its lower runtime and memory than fixed
thirds therefore do not demonstrate a cheaper way to perform the same restarts:
the larger adaptive runs performed no perturbations. Their comparison with one
long search is especially useful for diagnosing behavior at the final budget
boundary.

## Elapsed-budget findings and limits

Of 144 elapsed-budget workers, 137 reached their deadline and seven completed.
Seventy-two stopped in their initial fit without an incumbent; all such cases
had attempted one full fit and no proposals. No worker exception or numerical
fit failure was recorded. A missing incumbent is a time-budget outcome, not an
invented low score or an optimizer failure.

Only eight of the sixteen dataset/start pairs therefore support a paired median
likelihood comparison. Adaptive tied fixed thirds in five and lost in three;
it tied single in seven and won in one. These short ceilings do not establish
performance after longer exploration. The next elapsed-time study should use
allowances sufficient for initial fitting and multiple neighborhood scans,
selected from these measured costs and then frozen before evaluating new seeds.

All 194 planned records are present. `record-checks.json` verifies the 47 frozen
source fingerprints, identical inputs within all sixteen groups, and work
accounting. Maximum observed signal-delivery overshoot was 0.016 seconds. This
does not establish a production real-time guarantee.

## Budget-boundary diagnosis

`diagnose.py` replays the two largest adaptive-versus-single losses among normally
returned work-budget searches.
Both reproduce their saved scores within 1e-7. Each finishes partway through a
scan, with four full fits used and substantial full-fit budget remaining.

| Case (random start) | Adaptive returned score | Highest local candidate score | Highest verified refitted score | Full fits / allowance |
|---|---:|---:|---:|---:|
| 100 tips, short internal, seed 73 | -13088.510667 | -13080.296137 | -13088.510667 | 4 / 80 |
| 30 tips, short internal, seed 73 | -4447.094608 | -4442.644197 | -4447.094608 | 4 / 40 |

These are not fully verified improvements being silently discarded. The partial
scan has promising local candidates awaiting complete refitting and verification.
The resumable engine correctly waits for its scan to finish before making the
ordinary search decision; when the global proposal budget ends, that decision
never completes. Ordinary single search can refit candidates from its partial
final scan. This difference explains an actionable part of the comparison.

The next correctness/performance target is **explicit final-budget handling**:
preserve normal continuation across intermediate allowances, but at the global
proposal limit consider spending remaining full-fit allowance on already sampled
candidates. Any improvement must pass the same complete-pruning and numerical
checks; an unfinished scan must remain incomplete. Test the distinction between
an intermediate pause, a final proposal limit, and a final fit limit, including
failures and zero remaining fits. Do not promote a local candidate score directly
to a returned result. This study does not implement that policy change.

## Restart overhead and the next performance target

`profile_restarts.py` separately times production neighborhood enumeration in
two fixed-third, 100-tip BIONJ replays. It preserves every generated neighbor,
their sorted order, and random draws; these runs do not replace frozen outcomes.

| Replay | Outcome | Search seconds | Neighbor construction | Local fits | Full fits |
|---|---|---:|---:|---:|---:|
| Short internal | Returned; same score/topology/work | 76.50 | 52.85 | 15.40 | 6.83 |
| Unequal gamma | Deadline; partial result | 120.00 | 23.94 | 18.34 | 76.55 |

In the completed replay, six perturbation steps each constructed and sorted
194 full trees just to select one. This consumed 69% of search time. The gamma
replay constructed three such neighborhoods before its deadline, reaching 295
proposals and three full fits; it is not a timing replicate of the completed
original. Runtime varied materially from the frozen study, reinforcing the
host-load limitation. These measurements identify work to remove, not a claimed
speedup from an unimplemented optimization.

After final-budget handling, target **cheaper perturbation generation**. Generate
and order compact NNI descriptors, then materialize only the selected neighbor,
with differential checks for topology ordering, uniform selection, seeded draws,
features, and unchanged inputs. Benchmark complete restarts, not just sampling.
The incomplete gamma replay also shows that branch fitting remains important;
this study does not establish that compiled likelihood kernels are unnecessary.
Reevaluate allocation on new seeds with realistic time allowances after these
two bounded changes, keeping adaptive opt-in in the meantime.

![Paired score differences; missing timed comparisons are explicit](paired-likelihood.png)

## Reproduction

From the repository root, in the tested environment:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python validation/search_strategy_comparison/study.py run

python validation/search_strategy_comparison/summarize.py
python validation/search_strategy_comparison/check_records.py
python validation/search_strategy_comparison/plot.py

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python validation/search_strategy_comparison/diagnose.py

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python validation/search_strategy_comparison/profile_restarts.py

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -m pytest tests/infer/test_search_strategy_harness.py -q
```

`run N` limits one invocation to N additional workers. Saved outcomes are never
overwritten. The runner checks frozen source hashes before resuming; intentional
future implementation changes require a separate study rather than mixing results.
The 150-second subprocess guard records unexpected worker failures separately
from the 120-second work-run search limit and shorter elapsed-run limits.

## Completion checks

- Inference, core, distance, modification/rooting, random-tree/simulation, and
  I/O regressions: **2,840 passed, one intentional skip, one known unrelated
  failure**, in 289.13 seconds. This includes all four new deadline-harness
  tests. The failure is
  `tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`,
  which expects the existing time-tree wording “Compatibility only”. Alien-tree
  tests remain intentionally skipped pending redesign. See `regressions.txt`.
- All 194 records passed coverage, source-hash, input-identity, and work-accounting
  checks. No production source, public signature, default, or tolerance changed.
- Ruff passed on study, analysis, profiling, and harness-test code.
- The search tutorial was updated only in prose and republished using its
  previously executed 25 code cells, which contain no error outputs. The
  documentation built successfully in an isolated directory after the shared
  output-directory cleanup failed. A subsequent main build succeeded too. The
  local preview was restarted, and the new guidance and study-link target were
  checked at desktop and 390-pixel widths. The comparison plot was also inspected.
