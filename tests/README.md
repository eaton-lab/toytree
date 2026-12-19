# Running tests

The default suite covers the supported package, independent mathematical and R
reference targets, execution/checkpoint behavior, and release boundaries:

```bash
python -m pytest
```

Historical threshold algorithms and their experiment-replay tests have the
`threshold_research` marker and are deselected by default. They remain available:

```bash
# Archived algorithms and their study runners only.
python -m pytest -m threshold_research

# Everything, including archived experiments.
python -m pytest -m ""

# One archived module; explicit paths still respect the default marker filter.
python -m pytest -m threshold_research tests/pcm/test_threshold_pyro.py
```

The marker overrides replace the default expression in `pyproject.toml`.
Optional Pyro tests require the separately installed backend; ordinary package
and supported threshold tests do not. Use the isolated environment described in
[the Pyro study](../validation/pcm_inference/README-pyro-nuts.md) for those tests.

The R-reference and multigap posterior modules contain both supported and retired
sampler cases. Only collapsed or individual-move ablation cases are marked as
research; Gibbs and the supported blocked preset stay in the default suite.
The generic NUTS runner's tests also remain in the default suite and skip backend
execution when the optional dependencies are unavailable. Public import-isolation,
checkpoint compatibility, and rejection of unsupported research models/controls
remain release checks.

Research code and compact historical outcomes are retained under
[the threshold archive](../validation/pcm_inference/research/threshold/README.md).
Moving a test to the research selection does not change its assertions or erase
failed-study outcomes.
