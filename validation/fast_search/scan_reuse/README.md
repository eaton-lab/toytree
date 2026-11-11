# Neighborhood work and potential reuse

Tracing phangorn 2.12.1 on the 500-tip HKY seed-17 input gives three calls to
`pml.nni` and 2,982 calls to `optimQuartet`. ToyTree's existing profile also
records three scans and 2,982 alternatives. Scan count alone does not explain
the speed gap on this case. Instrumented runtime is not a benchmark. The extra
exported-function `fits` trace did not intercept the attached binding and is
not a valid fit count; do not use it.

A separate development-only experiment retains unaccepted fitted lengths as
possible future starting points. It compares repeating exactly the same local
scan, an intentionally favorable upper-bound experiment. Local scores are
independently checked and no improving alternative is lost in this small case.
It does **not** yet test intervening model or topology changes. No production
warm-start behavior has been added; actual whole-search gains and quality remain
unestablished. Raw warm-up/timing rows are retained in check_and_time.json.
