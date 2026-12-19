# Newton backtracking work counts

Instrumented copies retain the current safeguarded optimizer and hot point
calculation. The counter vector is: coordinate calls, trial point evaluations,
rejected trials, accepted trials, and accepted uphill-within-roundoff proposals
whose derivative improves. These are work counts, not performance measurements;
the first recorded elapsed time includes compilation.

For the 100-tip, 1,000-site sampled neighborhoods:

- Constant rates: 1,035 coordinates, 3,534 trials, 35 rejected trials.
- Gamma rates: 1,245 coordinates, 4,088 trials, 51 rejected trials.

About 1.0–1.2% of trial evaluations are rejected. A separate objective-only
backtracking path would avoid derivative work on very few evaluations while
requiring additional accepted-point work. It is not the next optimization target.
All sampled candidate scores were independently checked. These counts describe
these sampled neighborhoods, not every possible dataset or convergence regime.
