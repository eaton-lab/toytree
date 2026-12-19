# Starting-tree sensitivity and full-neighbor screening audit

This second pass adds `search_sequence_tree_multistart` and examines the limits
of the existing fixed-model NNI search. It does not change the single-start
search algorithm, its defaults, numerical tolerances, or model assumptions.
The first-pass independent phangorn references remain in [README.md](README.md).

## Public behavior

```python
result = toytree.infer.search_sequence_tree_multistart(
    [starting_tree], alignment,
    model=model, rate_mixture=mixture,
    n_random=3, seed=12, full=True,
)
```

Supplied starts run in their original order, followed by the requested randomly
labelled Yule topologies. Random starts use sorted alignment names and an integer
seed reproduces their order. They have incoming unrooted lengths
`min(0.1, max_length / 2)` and carry names rather than features from a supplied
tree. Duplicate topologies are retained: lengths and numerical starting points
can differ. An empty supplied collection can request random-only searches.
Caller-owned trees and observations are unchanged; a supplied Generator is
consumed normally. Encoded alignment observations are prepared once and reused.

All tree, label, shared-model, observation, and control validation occurs before
running searches. Numerical initial-fit failures are recorded with no eligible
result; all initial fits failing raises with details. A search that stops at a
budget or subsequent numerical failure retains its last verified tree, which
remains eligible to win. This is why a selected result need not be a completed
search. Per-start diagnostics retain that distinction.

The unrounded highest likelihood wins; exact ties retain the first start.
`starts` contains source, initial and final topology IDs, likelihood, gap from
the best score, stopping reason, completion flag, proposal/move counts, elapsed
seconds, warnings, and errors. `results` retains each full single-start result
in order, or None after a failed initial fit. `best_start`, `best_result`, and
`tree` identify the selected result. `complete` requires every requested search
to finish, and does not imply global optimality. Budgets apply independently
**per start**; adding starts increases total work. Searches run sequentially.

Repeated endpoint topologies measure search consistency, not confidence,
bootstrap support, or posterior probabilities. Full results keep per-start site
scores and fit reports, so memory also depends on the number of retained runs.

## Experiment design

`reliability.py` runs 16 cases crossing:

- Six or twelve taxa.
- Balanced or ladder-shaped generating trees of height 0.4.
- Two deliberately contrasting scenarios: 1,000 JC69 sites with homogeneous
  rates, or 200 JC69 sites with four-category gamma rates (alpha 0.5).
- Simulation seeds 17 and 29.

Site count and rate mixture change together in these two scenarios; the study
cannot separate their causal effects. Search uses the generating model/mixture,
so this is not a model-misspecification experiment.

Each alignment has six starts: a JC69-distance BIONJ tree with nonnegative
least-squares lengths, the endpoints of 1-, 5-, and 20-step NNI walks from the
truth, and two random labelled Yule topologies. Walks can revisit topologies,
so walk length is not topology distance. Recorded initial RF distances describe
actual separation. Perturbing the truth supplies favorable starts that would
not be available for empirical data; the design is diagnostic, not an unbiased
comparison of inference pipelines. Each search allows 10 scans and 1,000 NNI
proposals, with unchanged default branch-fitting controls.

Each case runs in a fresh process with single-thread BLAS/OpenMP settings and
a 300-second limit. The case records software versions, elapsed times, peak
process RSS, scores, RF distances, stopping reasons, warnings, and failures.
These are single diagnostic runs rather than repeated performance benchmarks.
The prior three-repetition measurements remain in the first-pass record.

At six taxa, the independent rearrangement iterator enumerates all 105
unrooted binary topologies. Each is fully branch-fitted for comparison. This
exhausts topology space, but does not prove a mathematical global optimum of
every continuous branch-length fit. The study also fully refits every neighbor
of each distinct six-tip endpoint reached by the searches.

## Outcomes

Across **96 starts**:

| Stopping reason | Runs |
|---|---:|
| Complete local scan (`no_improving_nni`) | 80 |
| Round budget exhausted | 14 |
| Local numerical verification failed | 2 |

No initial fit failed in these simulations. The two numerical stops reported
`Local NNI derivative or optimality verification failed`; their previously
verified results remain recorded. They were not relabeled as successful or
silently retried with weaker tolerances.

Sixty-five individual runs recovered the generating topology. Selecting the
best verified result recovered it in **13 of 16 cases**. These counts describe
this small, dependent collection of starts and simulations, not general success
probabilities. Eight multi-start cases completed every requested search. Some
completed runs still had lower likelihood than other starts: one six-tip result
was 1.0044 log-likelihood units worse, and one twelve-tip result was 118.7259
units worse.

For all eight six-tip alignments, the selected result matched the best score
among the 105 fully fitted topologies within 1.6e-11. All 840 exhaustive fits
succeeded. Agreement with the best fitted topology does not guarantee recovery
of the generating history from finite data.

The longest individual start took 13.82 seconds, the longest case including
its audits took 42.21 seconds, and the largest fresh-process peak RSS was
135.28 MiB. These are small 6/12-tip workloads and must not be extrapolated to
large alignments or large trees.

## Screening is exact scoring with restricted optimization

`screening_audit.py` creates two additional random starting trees per six-tip
case, fully fits each start, and then optimizes and fully refits **every** NNI
neighbor, including locally rejected ones. Across 16 starting fits and 96
neighbors, all calculations succeeded.

One neighbor was a material false negative of local screening. On the balanced,
1,000-site, seed-29 example, the five-edge fit changed the log likelihood by
**−124.1855**, whereas a full refit changed it by **+12.8741**. Both evaluate the
same topology, but the full refit can also change lengths outside the five-edge
neighborhood. Full pruning agrees with the cached local likelihood; the
limitation is the scope of optimization, not an inaccurate cached score.
The raw report includes the fitted starting tree, edge, interchange order, and
both gains. A regression test reproduces this discrepancy and independently
checks the cached score against full pruning.

This case does not show that the complete search necessarily stops there:
another locally improving proposal may still be available. It establishes that
local screening cannot certify that every rejected neighbor is worse after a
full refit. No tolerances were enlarged to hide the discrepancy.

## Budgets and local optima are different problems

`terminal_audit.py` reproduces two random starts for the balanced twelve-tip,
200-site gamma example (seed 17). With ten scans, the first stopped at a budget
with score −1586.5527, while the second completed at −1635.6109. Fully refitting
all **18** neighbors of the second endpoint found no improving neighbor and no
numerical failures. Thus local screening alone did not explain this endpoint's
inferior score under the tested fits.

Rerunning the same two starts with forty scans and 2,000 proposals gave:

| Random start | Stop after 10 scans | Score after 10 | Stop with 40 scans | Score after 40 |
|---|---|---:|---|---:|
| 0 | Budget | −1586.5527 | Complete | −1516.8850 |
| 1 | Complete | −1635.6109 | Complete | −1635.6109 |

More budget helped the unfinished run and did not move the already completed
one. Multiple starts provide access to different search paths; neither longer
runs nor agreement between runs certifies the global optimum.

The next search-development priorities are an optional fully refitted neighbor
check to assess screening, and bounded perturbation/restart or larger moves to
escape NNI-local optima. Joint substitution/topology estimation should follow
these reliability improvements. These are recommendations, not implemented
features of this pass.

## Reproduce and inspect

Run from the repository root in the development environment:

```bash
python validation/sequence_search/reliability.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python validation/sequence_search/screening_audit.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python validation/sequence_search/terminal_audit.py
python validation/sequence_search/reliability_summary.py
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer tests/core tests/distance tests/rtree tests/mod -q
```

`reliability.jsonl`, `screening_audit.json`, `terminal_audit.json`, and
`reliability_summary.json` retain raw measurements and summaries. The supplied
alignment is saved for small-tree comparisons; twelve-tip observations can be
regenerated from the saved generating tree, seed, site count, and mixture.
There are no new runtime dependencies or required R installations.

The 28 new tests compare independent runs and explicitly reproduced random
starts, row-order invariance, exact ties, duplicate starts, input ownership,
random-only calls, generator consumption, preflight rejection, partial and all
initial-fit failures, incomplete winners, fixed gamma/model assumptions, and
the screening fixture. Together with the 64 single-start tests they pass.
The full relevant regression run recorded **2,076 passed, one skipped, and one
existing unrelated failure** in 45.52 seconds; see `multistart-regressions.log`.
The failure remains the time-tree documentation assertion expecting
“Compatibility only”; the disabled alien-tree suite remains skipped.

The canonical search notebook was reexecuted and published, and the documentation
rebuilt. The expanded diagnostics were inspected at 1,280- and 430-pixel widths;
long tables and code use the existing horizontal scrolling. The successful
four-start tutorial reports the same endpoint topology from all starts, with
explicit explanation of rounding and why this agreement is not support.

The [next-stage implementation](ESCAPE.md) adds optional full-neighbor checks
and bounded perturbation searches; the original multi-start defaults remain
unchanged.
