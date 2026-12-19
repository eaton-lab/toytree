## Optional local acceleration

NNI proposals use private topology arrays so trial moves do not copy or reindex a tree. Full refits and independent likelihood checks still construct valid trees. The default NumPy evaluator batches the five local transition calculations.

Install the optional `toytree[acceleration]` extra and set the environment variable `TOYTREE_NNI_BACKEND=numba` before a search to use the compiled local likelihood and gradient evaluator. Set it to `numpy` to return to the default. An explicitly requested but unavailable backend raises an error. Numba adds compilation overhead to the first call; cached, repeated searches are the intended use. Full-tree pruning has a separate [compiled backend](infer-sequence-tree.md#optional-compiled-evaluation). Local evaluation speedups alone need not make a complete search faster.

The [NNI performance and compatibility record](https://github.com/eaton-lab/toytree/tree/master/validation/nni_engine) compares both paths with the previous implementation. The same budgets, candidate order, convergence checks, and independent verification apply to both backends.

For repeated searches, both `TOYTREE_NNI_BACKEND=numba` and `TOYTREE_PRUNING_BACKEND=numba` can be enabled together. Searches also reuse compressed observations across candidate fits, while rebuilding topology-dependent likelihood state. This preserves the numerical and full-neighbor checks; it does not increase the search budget. See the [combined acceleration and preparation study](https://github.com/eaton-lab/toytree/tree/master/validation/search_preparation) for measured timings and limits.


The compiled backends also accelerate checked transition-matrix construction without relaxing fit verification. The [parity progress record](https://github.com/eaton-lab/toytree/tree/master/validation/inference_parity) compares complete searches with phangorn under matched model assumptions and explains the remaining differences in search work. Optional acceleration does not currently bring complete-search speed to parity.

Compiled searches reuse unchanged likelihood factors during numerical NNI
verification. Very short or poorly conditioned probes retain the complete
calculation, with the same acceptance thresholds. The
[cached-probe performance record](https://github.com/eaton-lab/toytree/tree/master/validation/nni_probe_cache)
compares complete searches and local fits, including precision limits and cases
where acceleration brings little benefit.

The optional fixed-model fitter (`TOYTREE_BRANCH_BACKEND=coordinate`) now also
compiles complete branch-update sweeps. Independent full-tree convergence and
acceptance checks remain in place. The [sweep validation record](https://github.com/eaton-lab/toytree/tree/master/validation/compiled_sweeps)
reports modest fixed-topology fitting gains; complete-search gains remain limited.



Compiled pruning also avoids unnecessary rescaling of partial likelihoods. Tiny
probabilities trigger the original scaling calculation before they propagate;
all fit checks and search settings remain unchanged. This reduced the tested
mammal search time by 10% and 30–100-tip parameter-fit times by 16–17%, with
matching independently checked results. See the
[adaptive-scaling validation record](https://github.com/eaton-lab/toytree/tree/master/validation/adaptive_pruning_scale)
for numerical safeguards, measurements, and remaining limits.

### Experimental candidate screening

With `TOYTREE_NNI_BACKEND=numba`, explicitly setting
`TOYTREE_NNI_STRATEGY=screen` enables a faster heuristic. One compiled sweep
optimizes the five local branches. Candidates that still score below the
current tree are screened out; promising or numerically problematic candidates
continue through the usual checked fit. Accepted moves retain full-tree scoring
and refitting. The default, `TOYTREE_NNI_STRATEGY=checked`, fully fits and checks
every candidate.

A low score after one sweep is not an upper bound on a candidate's optimized
likelihood: screening can miss an improvement. Search history marks these rows
`screened`. With `verify_neighbors=False`, a stopped search does not certify
that every refitted neighbor is worse. `verify_neighbors=True` retains the
existing full-neighbor refits, subject to the search budgets, and can recover
improvements overlooked by screening at the final neighborhood.

In warmed, single-threaded empirical HKY searches, screening reduced median
runtime from 0.457 to 0.320 seconds (woodmouse) and from 3.432 to 1.880 seconds
(mammals), with the same final topologies and independently rescored likelihoods.
These small examples do not establish general speed or topology-recovery
guarantees, and ToyTree remains slower than phangorn in this comparison.
See the [strategy and quality validation record](https://github.com/eaton-lab/toytree/tree/master/validation/quartet_strategy)
for candidate audits, simulated workloads, and the remaining differences in work.


### Experimental compatible-move batching

Set `TOYTREE_NNI_BATCHING=compatible` to try several locally improving NNI
moves in one round when their six-node neighborhoods do not overlap. This
setting is independent of the evaluator and screening options above; `off` is
the default. Grouping moves can save neighborhood scans and full branch refits.
It can also change the search trajectory, so it does not guarantee the same
local optimum as accepting one move at a time.

Disjoint edits do not have independent likelihood gains. ToyTree scores the
actual combined tree, refits all its branches, and accepts only a verified
improvement. Failed batches leave the incumbent intact and fall back to single
moves if the refit budget permits. Failed refits still consume that budget.
History marks component moves `accepted_batch`; those rows share the combined
tree's verified and refitted likelihoods. Count actual fitting work using
`full_refits`, rather than counting these rows.

With screening and compiled evaluation enabled, the mammal HKY example fell
from 1.873 to 1.344 seconds: proposals decreased from 272 to 170 and full fits
from 11 to 8. Woodmouse had no compatible improving batch and no meaningful
speed change. The measured final topologies and independently checked
likelihoods matched. Six shorter GTR-plus-gamma simulations also reached the
same topologies and recovery errors with both schedules. These limited tests
do not guarantee equivalent outcomes for every alignment. The
[batching validation record](https://github.com/eaton-lab/toytree/tree/master/validation/compatible_nni)
includes timings, rollback and budget tests, simulated recovery, and a fresh
phangorn comparison.
The compiled pruning backend also accelerates cached branch-likelihood probes
used by numerical verification. In a subsequent paired comparison, this reduced
batched search time by 10% on woodmouse and 3% on mammals without changing
search work or final results. All numerical checks remain enabled. The
[probe validation record](https://github.com/eaton-lab/toytree/tree/master/validation/batched_profile)
reports these measurements separately from the batching gains; complete searches
remain about five to six-and-a-half times slower than phangorn on these inputs.


### Experimental joint-fit starting policy

The default joint fitter compares its current-parameter and neutral starting
points, returning the best verified fit. Set
`TOYTREE_JOINT_STARTS=first_verified` to stop at the first start that passes all
existing convergence, numerical-derivative, and feasible-perturbation checks.
If that start fails, the next is still tried. This applies to joint parameter
fitting both independently and during joint tree searches; it does not alter
fixed-model branch fits. `TOYTREE_JOINT_STARTS=all` restores the default.

A verified local optimum can be worse than one reached from another start.
This option trades comparison of starting points for speed; it does not certify
the same optimum as the default. Fit diagnostics list only starts actually
attempted. Keep the default when comparing starts is more important than speed.

In paired empirical tests with the other acceleration options above enabled,
this policy reduced median runtime by 40% on woodmouse and 23% on mammals.
Final topologies and independently checked likelihoods agreed in these cases,
but this is not a general quality guarantee. The
[joint-schedule validation record](https://github.com/eaton-lab/toytree/tree/master/validation/joint_schedule)
includes noisy-data comparisons, an explicit unequal-optima counterexample,
and a fresh phangorn comparison. Remaining runtime was about 3.6–4 times
phangorn's on these matched inputs.

After a complete topology scan leaves the previous verified joint fit selected,
first-verified mode reuses an independent copy of that fit and checks its
whole-tree likelihood again. The history status is `reused_verified`, with
zero additional `full_refits`; its solver diagnostics retain the original
verification certificate. Default all-starts mode continues to refit. This
saved a further 6–12% on the two empirical searches; see the
[verified-fit reuse record](https://github.com/eaton-lab/toytree/tree/master/validation/verified_fit_reuse).

First-verified joint searches also reuse that certified fit to start the next
fixed-model topology scan, avoiding an immediate repeat of branch fitting.
Public fixed-model searches retain their initial fit. Reused reports are
independent copies, retain the original certificate, and receive a fresh
likelihood check; `full_refits` counts only fits actually performed. See the
[initial-fit reuse measurements](https://github.com/eaton-lab/toytree/tree/master/validation/initial_fit_reuse)
for the additional measured savings and remaining speed gap.

The compiled NNI backend also uses compiled accumulation when building its
directional likelihood messages, preserving scaling and acceptance checks.
Paired tests found 4–8% additional savings on the tested searches; see the
[message-accumulation validation record](https://github.com/eaton-lab/toytree/tree/master/validation/nni_message_accumulation)
for numerical comparisons, workloads, and remaining limits.

Tree normalization no longer builds a likelihood cache that is immediately
discarded. This applies to both backends. In a measured 300-tip, 2,000-site
initialization-and-fit workload, peak process memory fell from 536 to 433 MiB;
this is not a measurement of a complete topology search. See the
[normalization validation record](https://github.com/eaton-lab/toytree/tree/master/validation/search_normalization)
for complete-search timings and the measurement boundaries.


Screening reuses the initial and final likelihood values from its scalar edge
updates. Close decisions are rescored with the original quartet evaluator, and
nonfinite results still require the checked fitter. Full-tree acceptance checks
are unchanged. See the [score-reuse validation record](https://github.com/eaton-lab/toytree/tree/master/validation/screen_score_reuse)
for matched timings and numerical boundary checks.

## Earlier fitting and memory records

Memory for cached messages grows with the number of edges, distinct site patterns, and rate categories. In the recorded single-thread experiment, a 30-tip, 1,000-site search starting one NNI away from the generating tree took about 3.7 seconds. This is a small, favorable workload, not a prediction for an arbitrary starting tree or a long alignment. See the [performance and validation record](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_search) for settings and limits.

Full branch refits also reuse unchanged subtree calculations during their numerical verification. This reduces refitting cost while retaining the same derivative and optimality checks and final full-tree score. The [cached verification study](https://github.com/eaton-lab/toytree/tree/master/validation/sequence_search/edge_cache) compares complete fits and bounded searches, including temporary memory costs. Joint parameter fits also reuse branch calculations at each fitted model; parameter and gamma-shape probes still use full pruning. The [joint verification study](https://github.com/eaton-lab/toytree/tree/master/validation/joint_fit_cache) checks numerical agreement and measures the speed/memory tradeoff. Faster checks do not change the search budgets or establish a global optimum.

Full likelihood evaluations also use faster four-state normalization and bounded reuse of forward calculations for rate-mixture gradients. These changes retain the same numerical checks and do not expand search budgets. See the [pruning performance record](https://github.com/eaton-lab/toytree/tree/master/validation/joint_pruning) for measured costs, memory limits, and harder workloads.

