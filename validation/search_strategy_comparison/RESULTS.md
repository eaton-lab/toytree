# Search strategy comparison results

Saved 194 of 194 planned workers. No missing worker is treated as success.

Fixed means fixed **thirds** of the work budgets, not the uncapped default fixed allocator. Elapsed runs retain the same work ceilings. Three elapsed repetitions reuse each dataset and are not independent simulations.

## Outcomes and resources

| Budget | Taxa | Strategy | Scored / runs | Complete | Deadlines | Failures | Median seconds | Median peak RSS MiB |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| work | 6 | single | 4/4 | 4 | 0 | 0 | 0.623 | 126.8 |
| work | 6 | fixed | 4/4 | 4 | 0 | 0 | 2.049 | 127.2 |
| work | 6 | adaptive | 4/4 | 4 | 0 | 0 | 2.071 | 127.3 |
| work | 30 | single | 4/4 | 0 | 0 | 0 | 9.722 | 133.8 |
| work | 30 | fixed | 4/4 | 0 | 0 | 0 | 10.522 | 141.5 |
| work | 30 | adaptive | 4/4 | 0 | 0 | 0 | 9.294 | 134.0 |
| work | 60 | single | 4/4 | 0 | 0 | 0 | 18.085 | 143.5 |
| work | 60 | fixed | 4/4 | 0 | 0 | 0 | 29.064 | 162.5 |
| work | 60 | adaptive | 4/4 | 0 | 0 | 0 | 16.798 | 144.6 |
| work | 100 | single | 4/4 | 0 | 0 | 0 | 35.265 | 159.2 |
| work | 100 | fixed | 4/4 | 0 | 0 | 0 | 63.953 | 192.1 |
| work | 100 | adaptive | 4/4 | 0 | 0 | 0 | 31.707 | 158.7 |
| elapsed | 6 | single | 12/12 | 6 | 6 | 0 | 0.811 | 126.4 |
| elapsed | 6 | fixed | 12/12 | 1 | 11 | 0 | 1.000 | 126.9 |
| elapsed | 6 | adaptive | 12/12 | 0 | 12 | 0 | 1.000 | 126.8 |
| elapsed | 30 | single | 6/12 | 0 | 12 | 0 | 2.000 | 132.0 |
| elapsed | 30 | fixed | 6/12 | 0 | 12 | 0 | 2.000 | 133.5 |
| elapsed | 30 | adaptive | 6/12 | 0 | 12 | 0 | 2.000 | 132.0 |
| elapsed | 60 | single | 3/12 | 0 | 12 | 0 | 3.000 | 140.4 |
| elapsed | 60 | fixed | 3/12 | 0 | 12 | 0 | 3.000 | 140.4 |
| elapsed | 60 | adaptive | 3/12 | 0 | 12 | 0 | 3.000 | 140.5 |
| elapsed | 100 | single | 3/12 | 0 | 12 | 0 | 5.000 | 152.7 |
| elapsed | 100 | fixed | 3/12 | 0 | 12 | 0 | 5.000 | 153.1 |
| elapsed | 100 | adaptive | 3/12 | 0 | 12 | 0 | 5.000 | 152.5 |

Failure counts above refer to worker/initial exceptions; numerical failures inside returned searches are retained separately in JSON. Completion means all requested local checks finished, not that a global optimum was found. RSS is the fresh process high-water mark, including imports and input preparation.

## Paired likelihood comparisons

- work, adaptive versus fixed: {'win': 6, 'loss': 4, 'tie': 6}.
- work, adaptive versus single: {'loss': 10, 'tie': 3, 'win': 3}.
- elapsed, adaptive versus fixed: {'tie': 5, 'missing_pair': 8, 'loss': 3}.
- elapsed, adaptive versus single: {'tie': 7, 'missing_pair': 8, 'win': 1}.

Differences within 1e-4 are reported as ties. Elapsed comparisons use the median available score per dataset/start; JSON records availability, and missing fits are never assigned an invented likelihood.

## Topology recovery

Normalized RF measures distance from the generating topology; lower is better. Wins below mean lower RF, not higher likelihood. Repetitions are summarized within each dataset/start as above.

- work, adaptive versus fixed: {'win': 1, 'tie': 15}.
- work, adaptive versus single: {'loss': 6, 'tie': 10}.
- elapsed, adaptive versus fixed: {'tie': 7, 'missing_pair': 8, 'loss': 1}.
- elapsed, adaptive versus single: {'tie': 7, 'missing_pair': 8, 'loss': 1}.

## Six-tip numerical references

- short_internal, seed 73: 210/210 fits; 105/105 topologies; best score -1523.747326282.
  - work single: 1/2 scored runs match; 0 lack scores; 0 exceed the numerical reference.
  - work fixed: 2/2 scored runs match; 0 lack scores; 0 exceed the numerical reference.
  - work adaptive: 2/2 scored runs match; 0 lack scores; 0 exceed the numerical reference.
  - elapsed single: 3/6 scored runs match; 0 lack scores; 0 exceed the numerical reference.
  - elapsed fixed: 6/6 scored runs match; 0 lack scores; 0 exceed the numerical reference.
  - elapsed adaptive: 6/6 scored runs match; 0 lack scores; 0 exceed the numerical reference.
- unequal_gamma, seed 97: 210/210 fits; 105/105 topologies; best score -1157.723930618.
  - work single: 0/2 scored runs match; 0 lack scores; 0 exceed the numerical reference.
  - work fixed: 2/2 scored runs match; 0 lack scores; 0 exceed the numerical reference.
  - work adaptive: 2/2 scored runs match; 0 lack scores; 0 exceed the numerical reference.
  - elapsed single: 0/6 scored runs match; 0 lack scores; 0 exceed the numerical reference.
  - elapsed fixed: 0/6 scored runs match; 0 lack scores; 0 exceed the numerical reference.
  - elapsed adaptive: 0/6 scored runs match; 0 lack scores; 0 exceed the numerical reference.

All 105 topologies are enumerated, but their branch lengths are fitted numerically from two starts. Agreement with this reference is not a proof of globally optimal continuous parameters.

## Failures and missing incumbents

- `{'n': 100, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 100, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 30, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'short_internal', 'seed': 73, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'bionj', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'adaptive', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'fixed', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 0}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 1}`: deadline; []; incumbent=False.
- `{'n': 60, 'scenario': 'unequal_gamma', 'seed': 97, 'start': 'random', 'strategy': 'single', 'budget': 'elapsed', 'repetition': 2}`: deadline; []; incumbent=False.
