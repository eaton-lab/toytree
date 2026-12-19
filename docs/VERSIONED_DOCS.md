# Versioned documentation artifacts

The default entry point is 4.0. The currently published 3.x documentation,
including the issue #142 correction, remains available under `3.x/`. The version
switcher labels 4.0 as development documentation until the built package is a
final release. The default documentation version does not change which package
version `pip install toytree` installs.

## Separate builds, one deployment

`docs/build_docs.py` builds the current tutorials and API reference with Zensical.
Pass `--site-url https://eaton-lab.org/toytree/4.0/` before generating the reference
so HTML canonicals, API JSON, text exports and `llms.txt` use the version prefix.
The Sphinx inventory uses paths relative to its version directory.

`docs/versioned_docs.py` assembles **prebuilt** sites; it never runs Git or
publishes. This deliberately avoids coupling the old MkDocs site to the new
builder or rebuilding the archived notebooks. Its small shared navigation layer
works with both rendered themes. It does not require a version-manager fork.

`docs/legacy-docs-lock.json` pins the published `gh-pages` commit
`cbc947b6144c43999de3a3b0551459ab0c406238` and SHA-256 of all 124 files. The label
is “3.x — legacy”: that site was not built from a verified exact 3.0.11 tag.
`fetch-legacy` downloads only that revision, rejects unexpected members and
symlinks, limits archive size, and verifies every file before accepting it.
Retain that Git revision; any future change to the lock needs explicit review.
The downloaded site and generated deployments stay outside source control and
Python distributions. Only tooling, policy, checksums and tests are tracked.

Assembly copies every legacy file. HTML pages receive a version switcher and
relocated absolute URLs; sitemap URLs receive the same prefix. Theme assets,
search data and saved plot fragments are unchanged. Instant navigation is
removed from rendered theme configuration so full page loads keep each version's
search, configuration and switcher links together. The source artifact is never
modified. `versions.json` in the assembled site records source provenance,
input hashes, legacy routing changes, and every output file hash except itself.

Version links prefer the corresponding page and retain a fragment only when it
exists in the target. Reviewed renamed-page mappings live in `docs/versions.json`.
Missing counterparts link to the other version's home. Without JavaScript these
remain ordinary links. Root page redirects preserve queries and fragments;
legacy-only bookmarked pages and sections route to 3.x instead of disappearing. `llms.txt` and
`objects.inv` remain available at the root as entry points to current reference
content. Each version keeps its own search index.

The output must be a new directory, separate from both inputs. Assembly runs in
a sibling temporary directory and renames it into place only after verification.
A failed build cannot replace a previous preview. `verify` checks the complete
output manifest, required entry points and pinned legacy asset preservation.
CI archives the complete site, including `.nojekyll`, and verifies it again before
any eventual Pages upload. An incomplete or single-version artifact fails closed.

## Local preview

Use an environment with `.[docs,test]` installed. Run these commands in order,
with BLAS, OpenMP, Numba and Rayon thread counts set to one. Choose new temporary
paths if these outputs already exist; do not remove a preserved archive merely to
reuse a name.

```bash
python docs/versioned_docs.py fetch-legacy --output /tmp/toytree-docs-legacy
python docs/build_docs.py --site-dir /tmp/toytree-docs-current --site-url https://eaton-lab.org/toytree/4.0/
python docs/versioned_docs.py assemble --legacy /tmp/toytree-docs-legacy --current /tmp/toytree-docs-current --output /tmp/toytree-docs-preview/toytree
python docs/versioned_docs.py verify /tmp/toytree-docs-preview/toytree
python docs/cli_docs.py --check --links /tmp/toytree-docs-preview/toytree/4.0
python -m http.server 8001 --bind 127.0.0.1 --directory /tmp/toytree-docs-preview
```

Open `http://localhost:8001/toytree/`. Serving the enclosing directory also tests
the production `/toytree/` prefix. Check both version links, renamed pages,
fragments, search results, figures, API links and narrow layouts. The local server
does not publish. Test the assembly and release boundaries offline with:

```bash
python -m pytest tests/docs tests/release -q
```

## Eventual deployment boundary

No hosting settings are changed by these tools. Prerelease docs remain a local or
Actions preview. Publication still requires separate authorization. The release
workflow only deploys after successful **final** package publication, with
`TOYTREE_DOCS_PUBLISH_ENABLED=true` and the `github-pages` environment approval.
It uploads the tested two-version artifact and does not rebuild it.

The live repository currently serves the `gh-pages` branch. Before using the
Actions deployment job, a maintainer must deliberately switch Pages to GitHub
Actions and configure the environment reviewers. Do not switch that setting as
part of preview work. Preserve the pinned legacy revision and the last deployed
artifact for rollback. A future public prerelease preview needs an independently
approved publication policy; this implementation does not enable one.
