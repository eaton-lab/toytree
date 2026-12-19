# Core and export installation validation

On 2026-12-07, validation of commit
`3b9650673b0161d048542ad843b7e311b6d928de` passed for the downstream tool's
requested core and CairoSVG export scope. The tested package version was
`4.0.0.dev1`; these artifacts are not the final `4.0.0a1` release.

## Installation boundaries

The declared extras remain separate: `acceleration` adds Numba, `bayesian` adds
PyTorch/Pyro, and `export` adds CairoSVG. A fresh wheel installation with only
`[test,export]` had no Numba, PyTorch, or Pyro installed. `pip check` passed.
Ordinary package imports, I/O, feature metadata, distance inference, consensus,
SVG drawing, and the CLI worked from the installed package outside the source
checkout. The installed package also wrote SVG, PDF, and PNG files with the
expected dimensions and nonempty image content.

The wheel and sdist were built from a clean export of the committed source after
removing the temporary build directory. Both passed Twine and distribution
metadata/content checks. A second wheel was built from the sdist without
fetching dependencies, installed in place of the first wheel, and passed the
same installed-package, CLI, export, and dependency checks.

The test environment used Linux and Python 3.12.4, NumPy 2.5.5, SciPy 1.18.1,
pandas 3.1.2, Toyplot 2.1.0, CairoSVG 2.9.1, Pillow 13.0.0, and pytest 9.2.0.
Cairo was available; Poppler provided PDF rasterization for pixel assertions.
Exact commands, versions, artifact hashes, and resource measurements are in
[`optional-backends.json`](optional-backends.json).

## Regression results

| Panel | Result |
| --- | --- |
| Save/export integration and annotation keys | 236 passed |
| Core, data, remaining I/O, modification, random trees, distances, remaining drawing, styles, colors, and networks | 3,731 passed; one Git-index check skipped in the exported source |
| The skipped Git-index check, rerun in the checkout | 1 passed |

This is **3,968 passing tests**, with no unresolved skip in the selected panel.
The three export/annotation files were omitted from the second panel because
they had already passed in the first. PDF/PNG tests checked state colors,
transparency, dimensions, and backend behavior. The core panel emitted one
expected root-highlight warning and eight threshold-chain mixing warnings;
there were no dependency compatibility warnings.

Each job ran sequentially, with numerical thread counts set to one. Sampled
aggregate process RSS peaked at 243.47 MiB in the core panel, and available
system memory remained above 11 GiB throughout the successful jobs. The guard
would stop a job above 6 GiB RSS or below 4 GiB available memory; none triggered.
Measurements sampled every two seconds are not exact process maxima,
particularly for short smoke checks. All 344 paused-study/TODO file hashes
remained unchanged; the index and source version were not modified by this run.

## Scope and remaining work

The initial isolated setup installed the acceleration and CPU Bayesian extras
successfully. After the user clarified that the downstream tool does not use
them, broad Numba and PyTorch/Pyro execution was deferred. Installation alone is
not evidence of runtime correctness. Those suites remain in the release workflow;
this record does not bypass or weaken them.

This run establishes local core/export compatibility, not a hosted OS/Python
matrix or a public release. The final alpha needs its own versioned artifacts,
release checks, and publishing gates. Public installation instructions must not
claim availability until the uploaded package has been installed successfully.

Raw logs, JUnit output, memory samples, scripts, and distributions are retained
outside the checkout in the recovery directory recorded in the JSON report.
The one initial download attempt failed because the sandbox blocked networking;
the authorized network-enabled installation succeeded. No tests were weakened
or production algorithms changed.
