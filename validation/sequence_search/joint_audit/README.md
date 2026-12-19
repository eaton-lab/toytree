# Joint-parameter NNI neighborhood audits

`search_sequence_tree_joint(..., verify_joint_neighbors=True)` adds an optional
check at a coordinate stall. Every binary unrooted NNI neighbor is jointly fitted
for lengths and the selected substitution parameters (and gamma shape when
selected). The existing fixed-model neighbor audit and default alternating
search remain unchanged.

## Contract

The audit holds its source topology, starting model and mixture fixed while
visiting both alternatives around each internal edge in deterministic index
order. Neighbor lengths are inherited, without the fixed-model local screen.
Each attempted joint fit consumes one proposal and one full fit, including
failures and neighbors previously considered by the fixed-model search. These
counts share the caller's total budgets; optimizer starts within one fit are
not separate budget units.

Every candidate is rescored by complete pruning with its own fitted model and
mixture before it can replace the best pair. A complete improving audit resumes
alternation. Improvements survive later fit failures, budget exhaustion and the
cycle limit, but do not certify the new neighborhood. Exact-budget completion
is recognized when the last required neighbor succeeds. Partial audits report
the limiting budget or numerical failure, and never set
`joint_neighborhood_verified`. Programming errors propagate.

`joint_audits` records each baseline fit and score, fitted results (failed attempts as
`None`), completion/status and work counts. The stage history records accepted
updates. Only a complete nonimproving audit at the final tree sets
`joint_neighborhood_verified=True`. `neighborhood_verified` continues to describe
only the separate fixed-model check. Full reports include all audit fits and
can use substantial memory. Unknown-site scores are restored in every report.

Completion establishes the outcome of these numerical fits and starting values,
not global parameter optimization, a global topology optimum, branch support,
or model-family selection. Restart orchestration with fitted models is deferred.

## Independent numerical audit

Run with the development environment and a single numerical thread:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python validation/sequence_search/joint_audit/study.py
```

The original eight cases were run serially in one process; subsequent larger
cases use fresh subprocesses with a 300-second total case limit. Existing JSON
files are retained. Software versions and thread settings are in `metadata.json`.
Timings are single observations, with other development checks sometimes running
concurrently; they are descriptive costs, not precise performance benchmarks.

The five- and ten-tip cases reproduce the earlier [joint-search study](../joint/):
500 HKY85 sites, kappa 3, frequencies (0.3, 0.2, 0.2, 0.3), balanced history/seed
17 or ladder history/seed 29, with homogeneous rates or four gamma categories
(alpha 0.7). Shape and seed remain confounded. Random starting topologies use
seed+100 and lengths 0.1. Starting kappa is 2, frequencies are equal, and gamma
alpha starts at 1.5. Both kappa and frequencies, plus gamma shape when applicable,
are estimated. Here the limits are expanded to 20 cycles, two fixed-model rounds
per cycle, 1,500 proposals and 200 full fits, with fixed-model auditing enabled.

At each completed endpoint the study uses the public `iter_nni_n` API to generate
neighbors and separately calls `fit_sequence_tree` and complete pruning. This
independent path does not call the new joint-audit implementation. All eight
small cases reached coordinate stalls; all 72 neighboring fits succeeded.
None improved its baseline. The largest gain was -0.3542 log-likelihood units.

| Tips | Seed | Gamma | Search seconds | Audit seconds | Best neighbor gain |
|---:|---:|:---:|---:|---:|---:|
| 5 | 17 | no | 0.79 | 0.47 | -28.588 |
| 5 | 17 | yes | 3.33 | 2.11 | -9.259 |
| 5 | 29 | no | 0.85 | 0.51 | -0.766 |
| 5 | 29 | yes | 2.38 | 2.40 | -1.129 |
| 10 | 17 | no | 6.73 | 5.15 | -12.959 |
| 10 | 17 | yes | 26.23 | 21.37 | -6.838 |
| 10 | 29 | no | 7.77 | 7.19 | -0.354 |
| 10 | 29 | yes | 47.97 | 34.03 | -0.649 |

These checks add roughly 60–100% to search time in these cases. They provide
no evidence that enabling the audit improves typical accuracy. They do support
leaving it optional. The existing exhaustive fits of all 15 five-tip topologies
remain the reference for these four five-tip simulations.

## Larger-case limits and next priority

The same 500-site homogeneous setup was also attempted at 30 and 60 tips.
The 30-tip alternating search stopped after 58.52 seconds with a numerical
failure from the existing joint fitter's independent derivative, optimality or
flatness verification. Its retained tree was therefore **not** a completed
coordinate stall. A separate prospective-cost audit visited all 54 neighbors in
172.15 seconds: only four fits passed verification; 50 failed those numerical
checks. The best of the four valid gains was -0.6156. These failures prevent any
claim that its neighborhood is nonimproving. The independent study continues
through failures to document them; the public audit stops at its first failure
and returns the best verified pair.

The 60-tip case failed verification during its initial joint fit, so no fallback
tree or neighborhood audit was available. The saved JSON includes the traceback;
the case was repeated once to capture that diagnostic after the original harness
reported only a nonzero exit. Neither larger case hit the 300-second limit.
These are observed limitations, not successful larger-tree validation.

The next development priority should be to diagnose the existing joint fitter's
verification failures on these reproducible larger inputs, separating optimizer
convergence from derivative/optimality/flatness diagnostics. Do not relax checks
or suppress failures to obtain apparent search completion. Only afterward should
joint-model restart or perturbation orchestration be expanded. The small-case
results provide no evidence that joint-neighbor audits should become the default.

## Tests and documentation

The joint-search tests now include independent public-neighbor replay, a separate
exhaustive 15-topology comparison, gamma-shape audit rescoring, preserved inputs,
unknown-site restoration, budget boundaries (zero/partial/exact completion),
corrupt scores and failures, and acceptance of a genuine improving fit followed
by failure, a budget limit, a cycle limit, or continued search. The latter tests
intentionally force an early coordinate stall to exercise orchestration; they
are not evidence that an ordinary search missed an improving joint neighbor.

The broad inference/core/distance/modification/simulation/I/O regression run
passed 2,481 tests with one intentional skip and one existing unrelated failure:
`tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`
expects “Compatibility only” in the time-tree overview. Two additional exhaustive
and gamma audit tests passed afterward. See `regressions.log` and
`additional-tests.log`. The final targeted rerun passed all 63 joint-search
tests; see `targeted-tests.log`.

The canonical search notebook was executed and saved, its Markdown republished,
and the documentation build passed. Desktop (1280×920) and narrow (430×880)
inspection verified the new code, output table and explanation, and the existing
right-facing comparison figure. Narrow code blocks/tables scroll horizontally.
The new validation link follows the repository convention and becomes available
remotely when these files are published.
