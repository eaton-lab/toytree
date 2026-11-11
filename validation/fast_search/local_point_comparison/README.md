# Exact site-level vector arithmetic: complete-search experiment

Each independent site receives the same ordered four-state arithmetic. Sites
are still accumulated in the original order. The prepared prototype uses full
scratch arrays; the blocked prototype keeps four sites in vector registers.
Neither changes Newton steps, stopping tolerances, cancellation checks or the
positive-state fallback. No new dependency or relaxed arithmetic is introduced.

Twelve local refinement boundary tests passed for each candidate. Twenty-eight
additional blocked tests check every short tail length, missing sites, signed
scalar terms, cancellation, and readonly coefficient storage.

The fresh-process panel (`results/summary.json`) contains four datasets, one
warm-up and three measured runs per mode: 36 measured outputs. All retain exact
trees, model parameters and scores, with independent NumPy likelihood checks.
The blocked candidate saved 2.4% on HKY100, 4.2% on HKY500 and 1.7% on GTR100,
but regressed 10.7% on HKY300. Timing drift is present in that case; the original
implementation's repetitions range from 4.95 to 5.63 seconds.

The HKY300 confirmation (`inprocess-4/summary.json`) rotates mode order in one
warmed process over five repetitions. All 15 measured outputs again match
exactly. Blocked and prepared median gains were 4.0% and 1.4%. CPU and elapsed
times differ by at most 0.8%, so scheduling contention does not explain the
variation. Frequency or other execution-environment effects remain possible;
there is no measured cause. Keep both panels and do not claim a uniform gain.

The blocked candidate proceeds to integration and a second seed in
`../site_vector_integration/`. Public docs remain unchanged. These comparisons
are against the preceding ToyTree implementation, not a new phangorn result.
