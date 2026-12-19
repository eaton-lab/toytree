# Index-keyed trial starts (rejected)

The complete-search experiment made no reuses on either selected dataset:
materialization changes internal indices and adjacency ordering between scans.
Therefore its near-baseline timings do not measure a warm-start benefit. All
results completed and passed independent likelihood checks, but this key design
is unsuitable. `clade_trials/` tests keys based on named taxon partitions instead.
