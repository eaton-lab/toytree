# Documentation guidance

These instructions apply to the documentation in this directory. Follow the
user's current instructions when they refine or override this guidance.

## Audience and level of detail

Write for scientists with moderate expertise in the method. Explain the
biological question, why the method is useful, what its results mean, and the
options that materially affect an analysis. Use a didactic, visual style without
turning pages into numbered textbook chapters. Balance explanation with a clear
route through one main demonstration and a few distinct, useful smaller examples.

Keep implementation details, exhaustive argument contracts, numerical derivations,
and development history in public docstrings, API reference material, or linked
validation records. Optional technical details and executable setup may be
collapsed when appropriate. They should remain accessible to readers and AI tools
without interrupting the main narrative. Do not remove necessary assumptions,
units, or limitations merely to shorten a page.

## Scope and cross-links

Give each page a clear purpose and link to the page that owns related material.
Fitting pages explain inputs, models, priors, identifying scales, fitting, and
convergence. Ancestral reconstruction pages start from an existing fit, link to
its fitting tutorial, and focus on ancestral questions, reconstruction, figures,
and interpretation. Avoid repeating input, fitting, scale, convergence, and
storage tutorials in reconstruction pages. Shared threshold guidance on sampler
choice, longer chains, parallelism, persistent storage and continuation belongs in
`pcm-fit-discrete-threshold-optimization.ipynb`; model-specific fitting pages link
there for these techniques. Keep any setup needed to execute a
reconstruction notebook unobtrusive.

Distinguish estimated biological quantities, posterior uncertainty, and Monte
Carlo error. For Bayesian models, identify the likelihood assumptions, parameters,
priors, and fixed or normalized quantities. Do not interpret an arbitrary latent
scale as measured physical units or a threshold gap as a transition rate.

## Examples and figures

Preserve manually curated wording, examples, and drawing choices where possible.
Read the current notebook before editing; working notebooks outside `docs/src`
are not substitutes for the canonical source and must not be overwritten.

Put imports in their own code cell, separate from setup and example code. Keep
later imports in separate cells near the examples that need them. Do not combine
imports with tree creation, simulation, plotting, or analysis in one code block.

Keep the method being taught visible as a standalone call or assignment. Do not
embed instructional calls inside pandas Series, DataFrame constructors, or other
display-formatting expressions. When a comparison benefits from a formatted
summary, compute and name the results in one code cell, then display those
variables in a separate cell. Prefer showing the actual returned type when that
is part of the lesson; iterators may be unpacked to show their yielded values.

Use comments and empty lines to make code readable. When an example generates
a random tree and traits, draw the tree with those traits before fitting.
Toyplot canvases render automatically in notebook output cells; do not add
`IPython.display` imports or explicit display calls for tree drawings.

For drawing style, consult the manually curated `drawing-basics`,
`anno-add-tip-text`, `anno-add-tip-tiles`, `anno-add-tip-bars`, and
`anno-add-tip-paths` notebooks. Keep legends, colors, dimensions, and annotation
choices consistent with the user's recent examples. Inspect rendered tables and
figures, including at narrow page widths.

## Evidence and publication

End method pages with references, cited near the relevant explanation. Prefer
original methods papers and primary documentation. Near the end, give a concise
validation section explaining the evidence for reliability and link to reproducible
records for full study designs and results. Preserve material qualifications and
failed cases without narrating every abandoned development experiment.

Describe R comparisons only when they were actually run, with matching model,
root, prior, units, and observation assumptions. Agreement with an R mathematical
reference does not establish a speed or accuracy advantage over an entire R
fitter. Omit commentary about absent R validation. Use an author-facing admonition
only for a material unresolved validation task.

Edit canonical notebooks in `docs/src`, then publish their outputs with
`docs/nb_to_md.py`. Execute changed examples, build the documentation, and check
relevant links and rendered output. Reuse verified outputs when only prose changes.
Keep bulky fit caches and temporary build products out of tracked documentation.

Build the full site with `python docs/build_docs.py`. The generated API reference
and agent-readable exports share the package's public declarations and
docstrings; see `API_REFERENCE.md`. Keep these generated outputs in ignored build
directories rather than adding them to notebook/page pairs or Git.

## Inference tutorial ownership

Use `infer.ipynb` for a concise introduction to the main inference workflows,
consensus/supertree methods, and component tools. Keep shared distance-matrix
requirements in `infer-neighbor-joining.ipynb` and residual definitions in
`infer-distance-fit.ipynb`. `infer-distance-trees.ipynb` and `infer-likelihood-trees.ipynb` own practical
workflow usage, common options, returned results, and validation links.
`infer-sequence-workflow.ipynb` preserves old links as a short routing page.
Keep algorithms, optimization mechanics, and component demonstrations in the
Tutorial section; `infer-mrp-matrix.ipynb` owns MRP encoding. Keep primary-tree
support distinct from the bootstrap consensus. The parsimony workflow is planned,
not implemented.
`infer-alignments.ipynb` owns file I/O and storage, and
`infer-sequence-models.ipynb` owns shared model definitions and simulation.
`infer-sequence-comparison.ipynb` owns fixed-topology information-criterion
comparisons, parameter counting, and interpretation of candidate rankings.
Method pages retain their distinct assumptions, successful examples, diagnostics,
and boundary cases, linking to shared guidance rather than repeating it.
Keep notebooks independently executable with short visible setup. Reuse the
main named simulation where it helps continuity, but retain exact or small
handmade data when needed to explain formulas, ambiguities, or failure cases.

For sequence examples, prefer simulation with `return_type="alignment"` or
explicit FASTA/PHYLIP parsing. Use short parsed FASTA examples when exact bases
are necessary to explain ambiguity, missingness, or saturation. Do not repeat
hand-built sequence dictionaries as tutorial setup. Separate distinct setup,
inference, fitting, annotation, and display steps with blank lines and concise
purpose comments, including in shared simulation blocks.

## Inference performance development hold

While work toward phangorn speed parity is ongoing, record experimental search
options, profiling, benchmarks, failures, and progress in development and
validation records. Defer public tutorial and changelog updates about this work
until the agreed performance and quality goal is met. Do not rebuild or execute
public tutorials for each optimization milestone. This does not defer corrections
to existing scientific explanations or independently requested documentation work.
