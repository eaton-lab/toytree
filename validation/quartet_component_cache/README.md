# Cached quartet component contributions

This validation-only prototype caches the four transformed component likelihoods
within a scalar quartet sweep. After each edge update it refreshes only the
changed pendant contribution; a central-edge update leaves all four unchanged.
It retains the original transition checks, multiplication and normalization
order, coordinate schedule, scalar optimizer, and acceptance rules. Production
code is unchanged.

## Decision and measurements

The initial complete-search results do not justify adopting the cache:

| Workload | Current median | Cached median |
| --- | ---: | ---: |
| Woodmouse | 0.13118 s | 0.13227 s |
| Mammals | 0.74493 s | 0.73448 s |
| 30 tips, constant rates, seed 11 | 0.39228 s | 0.39989 s |
| 30 tips, gamma rates, seed 19 | 1.59054 s | 1.95529 s |
| 100 tips, constant rates, seed 11 | 1.17648 s | 1.21202 s |
| 100 tips, constant rates, seed 23 | 1.21120 s | 1.17074 s |

Empirical runs use five alternating measured pairs after two warm-ups; simulated
runs use three pairs after one warm-up. BLAS threads are one. All other optional
accelerators are identical within pairs. The timer covers the public search,
including its internal validation; independent rescoring and work instrumentation
are outside the timer. No timing run overlaps tests or another timing run.

The large gamma regression prompted a dedicated five-pair repeat after two
warm-ups, saved as `gamma_repeat.json`. Both initial and repeated results are
retained. The additional cache costs 128 bytes per rate-category/site-pattern
combination, excluding array overhead. Peak process memory was not measured.
Less repeated arithmetic is not sufficient evidence of faster execution; these
results do not isolate memory traffic or a particular compiler decision as the
cause.

## Numerical evidence

The 702 kernel comparisons cover six nucleotide models and three rate mixtures,
including unchanged scalar-point controls. Sweeps agree exactly on returned
lengths, evaluation counts, and status with the current production sweep.
Twenty empirical endpoints and 24 initial simulation endpoints passed independent
frozen-NumPy likelihood rescoring within absolute 1e-7. Paired topology, proposal
counts, and fitted scores match. Simulation inputs remain unchanged. The repeat
also independently rescores every endpoint outside the timer.

The endpoint checker rechecks six saved R endpoints for context; it does not run
R. Its phangorn ratios use older adaptive-pruning measurements and are not new
matched-timing evidence. No public API, numerical tolerance, production code, or
tutorial changed, so a full production regression run and docs rebuild are not
claimed.

## Reproduction

Use single-thread environment settings and execute sequentially:

```text
python -m validation.quartet_component_cache.check_kernels
python -m validation.quartet_component_cache.benchmark
python -m validation.quartet_component_cache.scaling
python -m validation.quartet_component_cache.gamma_repeat
python -m validation.quartet_component_cache.check
```

The next experiment should address repeated objective evaluations around the
screening sweep, rather than add another contribution cache. Currently screening
scores the initial and final quartet separately from the scalar optimization
that already evaluates those states. Reusing a returned objective may remove
work without adding a per-pattern cache, but its normalization, failure handling,
and independent acceptance checks need explicit validation first.

The gamma repeat medians were 2.00965 s current versus 1.98568 s cached. The initial large regression did not reproduce; the repeat is only about 1% faster. The cache remains rejected because there is no consistent practical gain across workloads.
