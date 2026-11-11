# Local Fisher steps: mixed results, not retained

Twelve independent boundary tests passed. Full searches improved 7.6% at 100
HKY tips and 3.2% at 500, but regressed 2.5% at 300; the GTR control was neutral.
Final scores were unchanged within numerical precision, and all generating
topologies were recovered. These mixed gains do not justify changing the search
procedure without broader evidence. No production integration was made.

`results/summary.json` records all three alternating pairs, preceded by a full
warm-up. The benchmark was interrupted with exit 143; missing runs were resumed
from the identical snapshot. The partial interrupted timing is not used. See
`results/interruption.json`. Experiment and supporting-source archives preserve
the full dependency chain, including the older Fisher point fallback.
