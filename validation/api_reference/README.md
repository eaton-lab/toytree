# API reference validation

Validated on 2026-11-11 against base revision
`3fd5a221dc230a10ca80acdab026de6b54c26ac6`, with the API tooling and docstring
corrections in the working tree. The preview identifies the package as
`3.1.0.dev1` and marks its source as modified; exact-commit source links are
omitted until sources match a commit.

## Scope and checks

- Static extraction found 278 public package exports and 840 canonical API
  entries, including class members and equivalent bound calling forms. The
  extraction test confirms that it imports no ToyTree implementation modules.
- All 12 tests in `tests/docs/test_api_reference.py` passed. They cover lazy
  registries, public scope, inference arguments, bound signatures, expanded agent
  text, tutorial inputs, public cross-references, and build-directory ownership.
- Ruff and `git diff --check` passed for this change.
- The full Zensical build completed with no reported issues or Griffe docstring
  diagnostics. The builder verified all 840 public HTML anchors. A separate
  rendered-page check verified 1,840 local article links across the 17 reference
  pages, including their destination files and fragments, with no missing links.
- The website includes expanded Markdown text, JSON, `llms.txt`, and a public-name
  `objects.inv`. HTML, Markdown, and JSON share the same extracted records.
- Wheel and source archive builds used a fresh source copy with the actual
  generated website and API inputs present. Neither archive contained generated
  `site/`, `build/`, reference pages, or agent exports. Documentation dependencies
  were present only under the `docs` extra. The wheel was 1,282,780 bytes and the
  source archive was 1,045,919 bytes in this environment; these are artifact sizes,
  not reproducible-byte guarantees.
- An AST comparison with docstrings removed confirmed no executable changes in
  the three edited package modules. No numerical algorithms or inference defaults
  changed, so scientific regression suites were not rerun for this documentation
  change.
- Checksums and the file inventory confirmed all 344 protected files in the
  paused study and `TODO.txt` were unchanged. No notebooks were executed or edited.
  The Git index remained untouched.

## Environment and resource use

Checks ran one job at a time in an isolated documentation environment with
Python 3.11.9, Zensical 0.0.57, mkdocstrings 1.0.8, mkdocstrings-python 2.0.10,
griffelib 2.4.1, and PyYAML 6.0.2. `RAYON_NUM_THREADS=1` and
`OPENBLAS_NUM_THREADS=1` limited build concurrency.

The completed documentation build took 44.58 seconds including extraction and
copying, with a measured maximum resident set of 263,912 KiB and no swapping.
Generated reference files occupied 7,224,980 bytes on the website; `llms.txt`
was 2,481 bytes. These are local documentation-build measurements, not inference
performance claims.

## Drawing navigation follow-up

The Drawing navigation group now brings together draw methods, styles, layouts,
annotations, colors, and exported drawing objects. Its overview links to the
canonical method entries, preserving their existing URLs. HTML and plain Markdown
overviews resolve symbols through the shared inventory; `llms.txt` includes the
new overview. External Toyplot aliases are skipped before resolution, so adding
the drawing exports does not require runtime imports.

The updated inventory contains 281 exports and 857 entries. All 13 focused tests
passed, the full documentation build reported no issues, and all 1,882 local
article links across 19 reference pages resolved. The Drawing overview and its
nested navigation were visually checked through the local HTTP preview at a
desktop width. The initial packaging and resource measurements above predate
this navigation addition; package inclusion rules are unchanged.

## Remaining review

The initial browser restrictions on local-file URLs were resolved by serving
only the built documentation through a local HTTP preview. Narrow-screen review
of the new Drawing overview remains outstanding. Existing missing or brief
docstrings remain documentation gaps; the generator does not fill them with
inferred scientific claims. Nothing was published or posted to GitHub.

Reproduction commands and generated-file ownership are documented in
[`docs/API_REFERENCE.md`](../../docs/API_REFERENCE.md).
