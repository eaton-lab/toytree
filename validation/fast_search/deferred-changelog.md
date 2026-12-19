## Unreleased: opt-in persistent sequence search

Fixed-model and joint sequence searches accept `search_mode="fast"`, with
scoped acceleration settings, reusable likelihood state, compatible move batches,
and a reserved final checked fit. Failed certification returns the earlier
verified checkpoint. Defaults and standard-search behavior are unchanged.
Audits, adaptive allocation, and unavailable acceleration have explicit standard
fallbacks. The mode remains experimental; performance parity and broad quality
targets have not been reached. See the [validation record](https://github.com/eaton-lab/toytree/tree/master/validation/fast_search).

