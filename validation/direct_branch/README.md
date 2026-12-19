# Direct compiled branch-optimization experiment

This validation-only prototype is **not enabled by public inference methods**.
It explores direct coordinate optimization instead of adding warm-up sweeps
before the existing L-BFGS-B fit. It fits fixed-model branch lengths on unrooted
binary trees; it does not search topology or fit substitution parameters.

## Calculation and checks

For each branch, unchanged directional partials are projected into the
reversible model's eigenbasis. Their four products per pattern are coefficients
for trial likelihoods and analytical first and second length derivatives.
A serial Numba routine makes safeguarded Newton proposals with monotone
backtracking. When cancellation threatens a near-zero probability, it falls back
to the existing checked transition-matrix calculation. Fast math is disabled.
Directional messages are invalidated after changes and rebuilt lazily; their
products and scaling are also compiled. Transition memoization is bounded.

After each sweep, full-tree pruning checks the projected score. The final result
must also pass independent numerical derivative, nearby-improvement, nonworsening,
and nonflatness checks using the public branch fitter's steps and tolerances.
No public acceptance tolerance is relaxed. The prototype reports convergence and
verification separately; it does not silently substitute a failed candidate.

`check.py` compares spectral likelihoods/derivatives with frozen NumPy full
pruning for all six model families, a mixture with invariant sites, ambiguity,
missing observations, and zero/near-zero/long branches. Curvature is checked by
finite differences. `check_updates.py` verifies 180 arbitrary directional-cache
updates, including unary branches and multifurcations. These latter geometries
exercise the cache, not eligibility for the prototype solver. `fixtures.py`
checks input preservation, topology preservation, and independently rescores
the larger fitted trees with frozen NumPy pruning.

## Benchmark design

The simulation uses named 30-, 100-, and 300-tip unrooted trees, 2,000 sites,
HKY85 with kappa 3 and frequencies (0.3, 0.2, 0.2, 0.3), and fixed seeds.
Starting lengths are inflated by 50%; the topology is correct. This is a
favorable fixed-topology benchmark, not arbitrary topology search. Both ToyTree
backends are warmed and compiled; the current fitter and prototype run in
alternating order for three measured repetitions in one process per script.
Timings include final verification and result construction. No regression tests
run concurrently. These pilots do not measure fresh-process peak memory or
first-call compilation, and are not substitutes for broader release benchmarks.

`benchmark.py` separately uses the woodmouse and mammal distance-tree starts,
perturbed by three seeded NNIs, with fixed HKY parameters. The direct fitter is
roughly equal on woodmouse and remains somewhat slower on the mammal case.
This prevents recommending an unconditional replacement.

`reference.R` uses exactly the saved simulation inputs with phangorn 2.12.1,
fixed frequencies and exchangeabilities, and no topology/model optimization.
It runs one warm-up and three measurements. `compare.py` verifies that ToyTree
endpoints agree within 1e-7 and independently rescores the phangorn trees.
The stopping procedures differ; matching likelihoods do not imply identical
optimizer work or globally optimal fits. R has a positive minimum edge length;
ToyTree admits zero. This comparison does not change either policy.

## Final pilot timings

Median seconds over three warm repetitions:

| Taxa, 2,000 sites | Current fitter | Direct prototype | phangorn fixed-model fit |
| --- | ---: | ---: | ---: |
| 30 | 0.343 | 0.214 | 0.044 |
| 100 | 2.082 | 0.974 | 0.179 |
| 300 | 37.499 | 5.023 | 0.516 |

The prototype reduces these fitting times by about 38%, 53%, and 87%. Its
300-tip speedup is about 7.5×, but it remains about 9.7× slower than phangorn
on that case. `summary.json` gives ranges. All measured direct fits pass the
public-style numerical checks, and their scores differ from current fits by
less than 1e-7. `independent.json` and `phangorn-checks.json` record frozen-NumPy
rescoring. These gains cannot be advertised as complete-search speedups.

## Reproduction

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.direct_branch.check
python -m validation.direct_branch.check_updates
python -m validation.direct_branch.benchmark
python -m validation.direct_branch.scaling
python -m validation.direct_branch.fixtures
Rscript validation/direct_branch/reference.R
python -m validation.direct_branch.compare
```

The scaling script resumes completed sizes in its result file. Move the result
aside to repeat a completed run. Earlier pilot files retain the progression from
Python messages to compiled messages. The overstrict pilot used a tighter
experimental stopping rule and wasted work at the floating-point noise floor.
Files ending `initial-probes.json` used a smaller numerical-difference step;
the final benchmark uses the public fitter's step, and all final checks retain
its tolerances. These exploratory timings are not the final summary table.

## Remaining gates

Do not expose the prototype yet. It needs broader convergence and failure tests,
mixture-model fit benchmarks, extreme/boundary cases, memory measurements, and
coverage of eligible search refits. Public fitting must preserve the allocation
of indistinguishable stored edges, root stems, metadata, and failure reports;
this prototype deliberately rejects rooted/nonbinary solver inputs and does not
implement those public contracts. An eventual optional backend needs explicit
eligibility and fallback rules. Full-search and phangorn parity remain unproven.

A concrete next optimization target is backtracking at the rounding floor.
The 300-tip fit uses 54,614 scalar evaluations across nine sweeps. Investigate
roundoff-aware proposal handling while retaining the same independent final
derivative and optimality tolerances; do not silently loosen acceptance checks.
