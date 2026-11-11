# NNI strategy: compiled screening versus fully checked local optimization

## Decision and implementation

Keep the current fully checked strategy as the default. Add an explicit experimental
`TOYTREE_NNI_STRATEGY=screen` strategy, requiring `TOYTREE_NNI_BACKEND=numba`.
No public signatures, dependencies, or default numerical criteria change.

The screen runs one compiled sweep over the central and four flanking branches.
Each scalar update uses the existing safeguarded Newton optimizer, spectral
likelihoods, normalized conditional vectors, and positive-state cancellation
fallback. It independently reevaluates the resulting five-edge likelihood.
Nonfinite, out-of-bounds, decreasing, or promising proposals use the original
fully checked fit from its original starting point. Other proposals below the
incumbent are returned as screened candidates without claiming stationarity.

**This is a search heuristic, not a mathematical rejection bound.** A currently
poor candidate can improve with additional optimization. History records mark
screened candidates. Full-tree scoring and refitting of accepted moves remain;
`verify_neighbors=True` retains full-neighbor refits at the final neighborhood,
subject to budgets. It does not guarantee a global optimum. `checked` continues
numerical derivative and neighborhood checks for every local fit.

The initial eight-sweep prototype retained all local checks. It regressed on
mammals (3.422 to 4.139 seconds) and was not selected. Its code and measurements
remain in `candidate.py`, `kernel.py`, `local.json`, and `search.json`. The useful
change is reducing how much work is spent on rejected candidates, not simply
compiling the original optimization loop.

## Complete-search measurements

Three measured paired repetitions after warm-up, single-threaded BLAS, same host,
with optional compiled pruning, NNI and coordinate branch fitting enabled for both
strategies. These are hot-cache measurements; JIT startup is excluded. Timings
were run separately from regression tests and instrumentation.

| Workload | Checked | Screen | Speedup |
| --- | ---: | ---: | ---: |
| Woodmouse, 15 taxa × 965 sites, joint HKY fit | 0.457 s | 0.320 s | 1.43× |
| Mammals, 20 taxa × 3,179 sites, joint HKY fit | 3.432 s | 1.880 s | 1.83× |
| Simulated 30 taxa × 1,000 sites, fixed HKY | 1.624 s | 0.593 s | 2.74× |
| Simulated 30 taxa × 1,000 sites, fixed HKY + gamma | 6.167 s | 2.750 s | 2.24× |
| Simulated 100 taxa × 1,000 sites, fixed HKY | 3.985 s | 1.307 s | 3.05× |

All paired searches have matching final topologies and likelihoods within 1e-7.
The three simulated cases recovered their generating topologies (RF=0). This is
one seed per simulated case, not an estimate of general recovery probability.
All runs returned without numerical errors. Candidate budgets and stopping
reasons are saved. Larger trees, more seeds, difficult alignments, and broader
model-parameter estimation remain necessary before considering a default change.

## Fresh phangorn comparison and work counts

Installed phangorn 2.12.1, HKY with estimated base frequencies, constant rates,
matching input trees and lengths. Median R times including `pml` initialization
and `optim.pml` are 0.042 and 0.254 seconds. ToyTree public-search timings exclude
external endpoint rescoring but include internal initialization and verification.
Input parsing and start construction are outside both timers. These boundaries
are closer than earlier studies, but algorithms and convergence rules still differ.
ToyTree's screen strategy remains **7.63× and 7.40× slower**, respectively.

The separate instrumented runs distinguish work rather than attributing the gap
to language alone. On mammals, screening reduces full local SciPy optimizer calls
from 275 to 38, full local objective calls from 5,426 to 1,229, and independent
local derivative checks from 1,360 to 190. See `production-work.json` for exact
counts and nested times; cumulative times must not be summed as disjoint costs.
Scalar screening evaluations are additional work and are counted in proposal
likelihood-evaluation totals. The R trace reports 170 quartet optimizer calls,
12 edge-optimization calls, and 49 full `pml.fit4` calls on mammals; these routines
are not one-to-one equivalents of ToyTree counters. R still performs less local
search work than our 272 proposals. Source snapshots retain phangorn's compiled
quartet/edge calls, early rejection and compatible-move scheduling.

No accuracy advantage is inferred from our additional audits or slightly higher
empirical likelihoods. Both packages found the same empirical unrooted topologies.

## Independent validation

`check.py` independently rescores 12 empirical ToyTree endpoints, six R endpoints,
and 18 simulated endpoints using the frozen NumPy pruning implementation. All
agree within 1e-7. It also checks paired topology and convergence metadata.
`quality.py` fully optimizes all 302 alternatives in three simulated neighborhoods,
including gamma rates and a 100-tip case: there were no missed improving proposals
in this audit. This does not prove that screening cannot miss improvements.

Eighteen parameterized factor tests cover six nucleotide models and constant,
invariant, and gamma mixtures, every local order and edge, ambiguity/missing data,
and zero, tiny, and long trial lengths. Independent NumPy likelihoods and gradients
agree with factored calculations. Tests also check monotone sweeps and unchanged
inputs. Policy tests cover explicit selection, backend requirements, nonfinite and
failed sweeps, stale caches, history provenance, and full-neighbor audit behavior.

## Reproduction and limits

Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`. Run:

- `python -m validation.quartet_strategy.production`
- `python -m validation.quartet_strategy.scaling`
- `python -m validation.quartet_strategy.quality`
- `Rscript validation/quartet_strategy/reference.R`
- `python -m validation.quartet_strategy.check`

Run timing jobs sequentially. Instrumented runs are separate from timed runs.
`production.py` restores its public-call wrapper; experimental monkeypatch drivers
are single-threaded only. Ordinary tests do not require R. The R run emitted the
host's nonfatal `timedatectl` warning. Initial development commands with an incorrect
benchmark backend name, a test import, and a nonexistent regression path were
corrected and rerun; their failures are not successful inference results.

No memory, cold-start, 300–500-tip, or universal speed claim is made here. The
simulated candidate audit has a five-minute per-neighborhood cap; no case hit it.

## Next architectural decision

Numba suffices for the demonstrated scalar kernel; a Rust/Cython rewrite is not
justified by these measurements. Keep this policy opt-in while expanding quality
coverage. Next, prototype batching compatible accepted moves before a global
refit, with whole-tree likelihood checks and rollback. Compare it against this
screen strategy so its benefit is isolated. Persistent cache updates after moves
and model-fit scheduling follow only if that profile warrants them. These search
changes are intentionally not bundled into this first strategy release: otherwise
we could not isolate speed gains or attribute changed search outcomes.

## Final regression and publication checks

Accelerated inference/core/distance/rooting regressions: **2,732 passed**; default
inference: **2,241 passed**. Each has one intentional alien-tree skip and three
existing warnings. The final focused quartet/verification tests passed 25 checks.
Ruff passed. Versions and source hashes are in `environment.json`; counts are in
`regressions.json`.

The canonical search notebook received prose-only documentation, retaining its
verified numerical outputs. It was republished and the complete docs build passed
in an isolated temporary directory. Generated HTML contains the new heading,
strategy text, and validation link. Live desktop/narrow browser inspection could
not run: the existing server refused connection and the sandbox prevented a
temporary server bind. No figures or example code outputs changed.
