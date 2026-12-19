# Preparing and publishing 4.x

The current alpha candidate is [4.0.0a2](RELEASE_NOTES_4.0.0a2.md).
No release is authorized by this file.
The earlier scheduled push/issue closure remains paused. Do not alter
`TODO.txt` or the paused `validation/fast_search/final_pass` study as part of
release preparation.

## Validation before publication

`ci.yml` validates pull requests and pushes to main/development branches.
`release.yml` validates 4.x tag pushes and manual requests. Both call
`checks.yml` and share one concurrency group. Matrix jobs run one at a time;
Historical-draw replay, Bayesian, documentation and distribution jobs follow
sequentially. GitHub retains
at most one pending run per concurrency group; a newer pending run can replace
an older pending run. This is a resource limit, not a queue of every commit.

The full default suite runs on Linux/Python 3.12. Focused portability checks run
on Python 3.10 and 3.14, macOS and Windows. A separate Linux job tests optional
acceleration; another exercises CPU PyTorch/Pyro, including checkpoint contracts.
The full-suite job includes documentation/export extras and Cairo/Poppler so
documentation and PDF/PNG checks do not depend on incidental runner packages.
The historical-draw job uses the fixture's Python/NumPy/SciPy versions and
requires exact equality; environment mismatches fail that job. This separate
source replay does not claim to test a supported 4.0 package installation.
The docs job runs documentation and release-policy tests, checks manual-page
synchronization, builds the site, and validates CLI links. These jobs establish
candidate evidence; a workflow's existence is not evidence that every platform
has already passed.

The distribution job builds an sdist and a wheel from a clean checkout, checks
metadata and generated-file exclusion, installs the wheel, then builds/installs
the sdist. Both installations run `scripts/installed_smoke.py` with `python -I`,
which rejects checkout imports and blocks optional backends. Runtime smoke checks
cover metadata I/O, inference, consensus and HTML/SVG labels without CairoSVG.
The distribution checks compare both packaged license files with `LICENSE.txt`
and verify the BSD-3-Clause declaration. Test reports, the docs
preview and distributions are retained as run artifacts.

The default suite's archived-research exclusions remain unchanged. Optional
external/live checks are still separately requested: RAxML-NG, HyPhy and live
OpenTree/TimeTree access are not silently claimed by ordinary CI. Review skips
and current scientific validation records before a final release.

## Version and tag identity

The only package version source is `toytree/__init__.py`. Follow the PEP 440
sequence `4.0.0a1`, `4.0.0a2`, `4.0.0b1`, `4.0.0rc1`, then `4.0.0`.
Use the unprefixed tag convention established by `4.0.0a1`. The workflow also
accepts a leading `v` for compatibility. Development, local,
post-release and noncanonical spellings are rejected by the publishing workflow.

`scripts/release_tools.py candidate` verifies the source version, existing tag,
exact checked-out commit and clean package sources. The reusable checks receive
that commit SHA, not a moving branch. Distribution filenames and embedded wheel
and sdist versions must match the source. No tag is created by the workflow.

## Publishing is disabled by default

A tag push only validates and builds artifacts. A manual run also defaults to
`publish=false`. To publish later, all of the following are needed:

1. Explicit maintainer approval for the version and tested scope.
2. Repository variable `TOYTREE_PUBLISH_ENABLED` set to the exact string `true`.
3. A manually dispatched `release.yml` run, naming an existing tag and selecting
   `publish=true`.
4. Successful candidate checks in that same run.
5. PyPI Trusted Publishing configured for `eaton-lab/toytree`, workflow
   `release.yml`, environment `pypi`; configure that GitHub environment with
   required reviewers and appropriate tag restrictions before enabling publishing.
6. For documentation deployment, `TOYTREE_DOCS_PUBLISH_ENABLED=true`, the
   `github-pages` environment configured for required review, and Pages switched
   deliberately from the current `gh-pages` branch source to GitHub Actions.

Confirm the repository and PyPI settings before publication.
No token fallback is configured. Forks cannot publish through this workflow.

The publish job rechecks that the remote tag still points to the tested commit,
then uploads the exact tested artifacts without rebuilding. It then
creates a GitHub release using `--verify-tag`. Alpha/beta/RC releases are marked
as prereleases and are not marked latest. Final releases are marked latest.
Generated GitHub notes are a starting point; review the changelog and migration
guide before approving publication.

Prerelease documentation remains an Actions artifact (`docs-preview`), suitable
for downloading and reviewing locally. It never deploys over the stable website.
The preview contains frozen `3.x/` and new `4.0/` documentation, with 4.0 as the
default and a development label derived from the built package version. For a
final release, the complete tested artifact deploys only after package
publication succeeds and the separate docs gate is enabled. It is verified again
before uploading; it cannot replace the site with only one version. See
[versioned documentation](../docs/VERSIONED_DOCS.md) for the pinned archive, local
preview commands, rollback boundary and required Pages configuration. No public
versioned preview has been deployed by this implementation.

If publication partially succeeds, inspect PyPI and GitHub before retrying.
Published artifacts are immutable: do not replace an existing version or enable
automatic skipping of existing files to conceal mismatches. Complete the missing
release record/documentation deliberately, or prepare a new version as appropriate.
Do not toggle repository settings, push a tag or dispatch a publishing run as a
test of the configuration.

## Local checks without publication

Install `.[test,docs,export]` plus `build`, `twine` and `packaging` in an isolated
environment. Run release/doc tests, build into a new output directory, inspect
the distributions, and install them into a separate environment. Keep BLAS,
OpenMP, Numba and Rayon at one thread. Run one process at a time.
PNG and PDF checks also need the Cairo system library and an installed text
font. Install Poppler's `pdftoppm` and `pdftotext` to check the appearance and
content of PDF labels.

The compatibility report and reproducible baseline-audit instructions are in
`validation/release_4_0/README.md`. All hosted-platform and publication checks
remain pending until they are actually run. Creating this infrastructure does
not declare 4.0 beta-ready or authorize closing release-dependent issues.
