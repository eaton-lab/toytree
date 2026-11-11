# Empirical search validation design

1. Use ape 5.8.1 woodmouse (all 15 taxa, 965 columns) and phangorn 2.12.1
   yeast (all eight taxa, first 2,000 columns) and Laurasiatherian
   (20 evenly spaced input-order taxa, all 3,179 columns). Selection rules are
   fixed before fitting; no site or taxon selection by search outcome.
2. Start with the existing JC69/BIONJ/NNLS workflow. Resolve any polytomies
   with zero lengths and seed 0. Add two starts made by three NNI walk steps,
   seeds 71 and 73. A walk can reverse a previous step; compare actual topology IDs.
3. Use homogeneous HKY85, initially kappa=2 and frequencies .3/.2/.2/.3;
   estimate kappa, frequencies and lengths. No gamma or invariant component.
   This is a computational comparison, not a biological model selection study.
4. Woodmouse distance-start budgets: 100 proposals/30 refits, 300/100, 1000/300.
   Compare all three starts on each dataset at the same 1000/300 allowance.
   Set max_cycles=10, max_rounds=30 and verify_neighbors=True throughout.
   Each run is independent, not a warm continuation. Stop a worker at five minutes
   and retain its timeout. Timings measure the search (not construction of the
   starting tree), once per case; do not claim a speed ranking from these timings.
5. Check unchanged input alignment/start, taxon sets, finite nonnegative lengths,
   tree links and independently rescore each returned tree/model pair. Preserve
   numerical failures and budget stops, not just completed endpoints.
6. Compare saved endpoints with phangorn pml using identical Newick lengths,
   frequencies and exchangeabilities, mean-rate normalization, stationary root,
   one rate category, zero invariant fraction and rate=1. Then run optim.pml HKY
   NNI from the same distance start, and rescore that output in ToyTree. External
   optimizer effort/constraints differ: this is not an equal-time competition.
7. Report score/topology/parameter sensitivity to budgets and starts. Coordinate
   stalls verify fixed-model NNI neighborhoods only, not jointly optimized
   neighborhoods or global optima. Keep existing defaults unless broader evidence
   warrants changing them. Publish measured guidance and frozen reference tests.
