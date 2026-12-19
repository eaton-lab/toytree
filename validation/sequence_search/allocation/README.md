# Allocate search work and profile full branch refits

This stage adds optional per-attempt proposal and full-fit limits to
`search_sequence_tree_perturb`. It does not change likelihood calculations,
optimization tolerances, search defaults, or model fitting. The previous
[escape experiment](../ESCAPE.md) showed that an initial search could consume
its entire global budget before any perturbation began.

## API and accounting

```python
result = toytree.infer.search_sequence_tree_perturb(
    tree, alignment,
    n_perturbations=2,
    max_evaluations=300,
    max_evaluations_per_attempt=100,
    max_refits=60,
    max_refits_per_attempt=20,
    full=True,
)
```

Each attempt, including attempt zero, receives the smaller of its optional cap
and the remaining total. Caps must be positive integers or None. None preserves
the old allocation. Totals at least `(n_perturbations + 1) * cap` reserve enough
of that budget to launch every requested run, provided the other total also
permits it. Unused work stays available to later attempts but is not spent
automatically after the last requested run. Caps are not wall-time limits.

The attempts table adds `proposal_limit`, `refit_limit`, and `budget_scope`.
For budget stops, scope is `attempt` or `total`; ties between the cap and the
remaining total are reported as total. Other stopping reasons have no budget
scope. A run stopped by a cap remains incomplete, even if all requested runs
were attempted. The returned best tree still requires a verified improvement;
failed fits remain recorded and consume their work allowance.

The 17 allocation tests independently reproduce seeded adaptive walks and
single-start searches with the recorded allocations, check exact total/cap
boundaries, injected fit failures, invalid controls, and unchanged behavior
when limits do not bind. Existing likelihood, neighbor-check, perturbation,
and multi-start tests remain in place.

## Equal-budget experiment

Run `study.py run` with the repository environment and one thread for OpenBLAS,
OMP, and MKL. Each worker runs in a fresh process, warms the likelihood path,
and has a 180-second external wall limit. Saved files are reused on reruns;
remove only a specific study result to regenerate it. `metadata.json` records
versions and settings. `summarize.py` checks work accounting and produces
`summary.json` from the raw worker/profile records.

There are six matched datasets: 30, 60, and 100 taxa with two simulation seeds.
Seed 17 uses a balanced generating tree and seed 29 a ladder. Shape and seed
are therefore not independently varied. Each alignment has 200 sites under
JC69, generated on a height-0.4 tree. Each case starts from a distant, independent
Yule topology with incoming lengths 0.05. These intentionally small budgets and
short alignments stress allocation; they are not sufficient for reliable
large-tree inference or a benchmark of long-alignment scaling.

The four strategies use the same starting tree, observations, model, and total
limits within each case:

- **Uncapped:** at most two one-step perturbations, with no per-attempt cap.
- **Short:** two one-step perturbations with per-attempt caps.
- **Long:** two four-step perturbations with the same caps.
- **Random:** the original tree and two independently drawn Yule starts, with
  the same per-attempt caps. Random starts have lengths 0.1, matching the existing
  multi-start initialization. The study calls the component single-start method
  explicitly to enforce both caps on every independent start.

Each capped attempt can evaluate two complete NNI neighborhoods and perform
three full fits (initial fit plus up to two accepted moves). Totals allow three
such attempts: 324, 684, and 1,164 proposals at 30, 60, and 100 tips respectively,
and nine full fits. Uncapped search can use these totals in one run. All use
20 rounds per run, the existing 500-iteration solver limit, and local screening
without the optional terminal full-neighbor audit. This holds the checking
procedure constant across strategies. It does not establish audited completion.

These are equal **maximum work budgets**, not equal realized costs: restarts
repeat initial fits, early failures may consume less work, and different
optimizations require different numbers of likelihood evaluations. Raw records
include actual proposal/refit counts, likelihood gain from the common fitted
initial tree, gain per proposal/refit/second, normalized RF distance to the
simulated tree, completion, warnings, failures, elapsed time, and peak process
RSS. Final scores are independently recomputed by full pruning. Timings are
single diagnostic measurements, not repeated performance estimates or speedup
claims; some ran alongside regression checks on the same host.

### Allocation results

All 24 runs returned independently rescored trees without numerical failures or
wall-time overruns. All remained incomplete under the deliberately small work
budgets. Every uncapped run used its proposal budget on attempt zero; every
capped strategy ran all three requested starts.

Log-likelihood differences below are relative to the uncapped result on the
same dataset (positive is higher). They are not comparable between datasets.

| Tips | Seed / shape | Short | Long | Random | Highest score |
|---:|---|---:|---:|---:|---|
| 30 | 17 / balanced | 11.723 | 4.904 | -44.278 | short |
| 30 | 29 / ladder | 2.030 | 3.882 | 75.470 | random |
| 60 | 17 / balanced | -4.787 | -66.003 | -116.165 | uncapped |
| 60 | 29 / ladder | -0.000 | 6.328 | -64.594 | long |
| 100 | 17 / balanced | -8.022 | 22.778 | 137.846 | random |
| 100 | 29 / ladder | -0.020 | 2.139 | -67.895 | long |

Short and long perturbations and independent random starts each won at least
one case; uninterrupted refinement won another. There is no consistent winning
strategy or supported universal cap. A raw score gain is not necessarily a
runtime gain: the measured gain per second favored uninterrupted refinement in
four cases and independent starts in two. These single-run timings are
exploratory, especially because host activity varied. No general speedup is
claimed.

Normalized RF distances remained approximately 0.963–1.0. These random starts and small budgets recover few
generating splits. Improved likelihood here is useful evidence about allocation,
not evidence of reliable topology recovery. More work, better justified initial
trees, longer alignments, and broader replicated studies are needed before
recommending inference settings.

Observed search runtimes ranged from about 5.6 to 116.4 seconds. Matched proposal
budgets were fully used; uncapped runs used seven full fits, while capped runs
used nine because they repeated the initial fit. The raw records expose these
cost differences rather than treating every proposal or fit as equal CPU work.

Decision: keep both caps opt-in, expose their actual use, and prioritize the
likelihood evaluation bottleneck identified below before further default tuning.

## Full-refit profiles

Profiles cover 30 and 100 tips with the same 200-site observations, using
homogeneous JC69 and a fixed four-category gamma mixture (alpha 0.7). The gamma
profiles intentionally use the same observations to compare computational work;
they are not a model-recovery experiment. A 170-second internal deadline would retain partial profile data before the
180-second worker deadline; no profile hit it. The profiler wraps the entire public
fixed-topology branch fitter. It preserves solver convergence and independent
derivative/optimality checks, including failed fits. No numerical verification
has been removed to improve timing.

Function timings are inclusive: pruning time overlaps optimization and
post-optimization checks and must not be added to them. Preparation is measured
from `_SequencePruning.__init__`; time outside `minimize` includes independent
verification, preparation, copying, and report construction. The raw function
records allow these interpretations to be checked against source code.

### Profile results

All four fixed-topology fits converged and passed their existing independent
checks. Inclusive profiler results (seconds include profiler overhead):

| Tips | Mixture | Full fit (s) | Optimizer | Outside optimizer | Preparation |
|---:|---|---:|---:|---:|---:|
| 30 | homogeneous | 0.946 | 41.4% | 58.6% | 0.239% |
| 30 | four-category gamma | 4.776 | 57.6% | 42.4% | 0.039% |
| 100 | homogeneous | 9.737 | 43.1% | 56.9% | 0.049% |
| 100 | four-category gamma | 41.494 | 47.4% | 52.6% | 0.011% |

Preparation is a subset of time outside the optimizer, not an additional share.
The source's post-fit loop performs independent finite differences and feasible
perturbations for every fitted edge, repeatedly invoking whole-tree pruning.
`_SequencePruning.evaluate` dominates inclusive fitter time. This supports
profiling and optimizing repeated likelihood evaluations before further input
preparation work. It does not justify dropping derivative or optimality checks,
loosening tolerances, or claiming a measured compiled-code speedup.

A useful next prototype is faster single-edge perturbation evaluation using
validated directional likelihoods, with full-pruning equivalence checks and
final independent rescoring. First establish agreement for zero edges, mixtures,
and numerical boundaries, then measure the benefit. Alternatively, a compiled
pruning kernel should be assessed against these same reference calculations.
Neither optimization is implemented in this allocation-only stage.

## Regression and documentation checks

`regressions.log` records **2,118 passed, one skipped, one known unrelated
failure** across inference, core, distance, random-tree, and modification tests.
The existing time-tree documentation assertion expects “Compatibility only”;
the disabled alien-tree test remains skipped. All 17 new allocation tests and
25 earlier perturbation tests pass.

The search tutorial was executed and saved, published, and rebuilt. The new
example separates the inference call from its allocation table, preserves
right-facing figures and independent scales, and documents incomplete runs
without implying that restarts guarantee an improvement. Desktop (1280 × 920)
and narrow (430 × 880) inspection checked the code, allocation table, and
explanations; wide content scrolls within its container.
