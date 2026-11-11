# PCM cleanup and hardening

This pass prepares PCM for review and a later commit. It does not stage or commit
files. The recoverable pre-cleanup snapshot is
`/tmp/toytree-pcm-cleanup/pre-cleanup.tar.gz`; adjacent files record the original
working diff, index diff, status and SHA-256 identities. The archive includes
tracked and non-ignored untracked files, including the preceding inference and
drawing work. Ignored fit caches and build products are not source snapshots.

## Organization and migration

Use `toytree.pcm` or `tree.pcm`. The public registry remains lazy and contains 78
public functions/result classes. Private imports move according to `moves.json`.
There are no old-private-package forwarding modules. Active code, tests, examples
and source-provenance runners use the new paths. Historical reports, frozen
source snapshots and archived notebooks retain their original identities.

The [architecture guide](../../toytree/pcm/ARCHITECTURE.md) defines ownership,
observation contracts, random streams, optional backends and extension points.
The Gaussian covariance/pruning paths, CTMC kernels, threshold samplers,
regression objectives, existing parallel threshold execution and Sankoff scorer
are retained. Direct-Q CTMC model construction now belongs to `discrete`, so fitters do not
depend on simulators. General validation and RNG helpers now belong to `_shared`;
identical regression input wrappers use the shared identity aligner directly.
Threshold result presentation is separate from chain execution. Nonlinear
checkpoint I/O is separate from sampling.

Removed source:

- The superseded `diversification/blomberg.py` K prototype.
- The unfinished `traits/phylo_anova.py` prototype; supported PGLS ANOVA remains.
- Empty `phylocom/metrics.py` metric/null-model stubs and the constant-returning
  community metric placeholder.
- The `_threshold_diagnostics.py` forwarding module and duplicate private export
  registries.
- Obsolete executable demonstrations in implementation modules.

Community simulation and birth–death research remain under `experimental`,
outside the public API. Unimplemented birth–death entry points fail explicitly;
original derivation sketches are preserved in `birth_death_notes.md`. The
inherited `picante.R` snippet is retained under `references` with a provenance
qualification. The dense `pgls_matrix` reference is supported and retained.

## Intentional result corrections

These changes are scientific corrections, separate from module relocation:

- Equal splits now returns one value per tip, includes the pendant edge at full
  weight, divides ancestral contributions at each downstream branching event,
  and excludes the root stem. Multifurcations use their actual child counts.
  For `((a:1,b:1):1,c:2);`, ES is `(1.5, 1.5, 2)` and DR is `(2/3, 2/3, 1/2)`.
  Previously the pendant edge was omitted and internal-node rows were added.
- DR remains reciprocal ES. Zero ES produces infinite DR; no epsilon is added.
- Ensemble summaries use the 2.5th and 97.5th percentiles, correcting the former
  0.025th and 0.975th percentile calls. One-tree sample SD is undefined (NaN).
- Ensemble calculations parse tree files, skip blank lines, count actual trees,
  align unique tip identities and preserve input order. Files and workers close
  on errors as well as success, with a bounded number of submitted tasks.
- RED now includes the first internal node, which its old slice omitted. It
  rejects nonfinite/negative edges before interpolation and retains explicit
  failure for a zero interpolation path.

Independent hand-calculated binary and multifurcating fixtures test these
corrections. No optimizer settings, sampler transitions, convergence thresholds,
scientific reference tolerances or numerical accumulation order are relaxed.

## Supported persistence

`checkpoint_fixtures` contains trusted checkpoints captured from the original implementation,
with hashes in `checkpoint_fixtures_sha256.json`. `checkpoints.py` verifies them
against uninterrupted original runs. Threshold fixtures cover BM/OU with Gibbs
and blocked sampling and resume using parallel chains. Nonlinear fixtures cover
linear, step and sigmoid response functions, plus an interrupted sweep that
consumed randomness before failing. Both nonlinear continuation entry points
replay that sweep exactly and preserve its failure record.

The nonlinear reader remaps only the legacy `AssayData` class path. Its source
compatibility bridge requires the exact old fingerprint, the exact tested new
fingerprint and the captured numerical environment. Unknown source/environment
changes remain errors. New checkpoints record the environment explicitly;
legacy fingerprints are retained when continuing an old checkpoint. The loader
does not claim compatibility for arbitrary pickled internal result objects.

## Reproduction

Run from the repository root with the development Python, single-thread BLAS and
OMP for comparable local measurements. Optional Bayesian checks use the existing
isolated `/tmp/toytree-pgls-pyro` environment; Pyro is not added to runtime
requirements.

```bash
python -m pytest tests/pcm -q
python -m pytest tests/pcm/test_bayesian_nuts.py tests/pcm/test_pgls_bayesian.py \
  tests/pcm/test_pgls_hierarchical.py tests/pcm/test_pgls_nonlinear.py \
  tests/pcm/test_pcm_cleanup_contracts.py -q
python -m validation.pcm_cleanup.checkpoints verify /tmp/checkpoint-fixture-copy
python -m validation.pcm_cleanup.probe /tmp/pcm-probe.json
python -m validation.pcm_cleanup.audit_relocation \
  /tmp/toytree-pcm-cleanup/pre-cleanup.tar.gz
```

Copy the frozen fixtures to a scratch directory before standalone verification.
Exact legacy continuation is meaningful only in the recorded environment; a
mismatch is not permission to weaken production provenance checks. The default
suite excludes `threshold_research`; these experiments are retained separately
and are not promoted to supported algorithms by this cleanup.

## Review and commit boundaries

The cleanup manifest identifies changes relative to the fresh snapshot, not
merely relative to Git HEAD, so preceding uncommitted work stays distinguishable.
A later staging pass must include the pending PCM implementation files that were
already untracked before this cleanup; relocation alone is not a standalone
commit against an older PCM implementation.

Suggested sequence after review:

1. Remove obsolete prototypes and preserve the research/reference material.
2. Relocate packages, consolidate the public registry and update active imports,
   including inference MRP's private Sankoff import.
3. Consolidate shared helpers, separate result/checkpoint presentation, and add
   the narrow continuation bridge with fixtures.
4. Commit ES/DR, percentile and RED corrections with their independent tests.
5. Commit architecture, migration, validation evidence and the reviewed manifest.

Keep unrelated inference, drawing, annotation and public tutorial edits out of
this series. Required private-import/link corrections are listed explicitly in
the manifest. Test outcomes, measured comparisons and remaining commit blockers
are recorded below after validation.

## Validation outcome

| Check | Outcome |
| --- | --- |
| Original default PCM baseline | 1,620 passed, 37 skipped, 212 research deselected |
| Default PCM after cleanup | 1,632 passed after the targeted assertion correction, 39 skipped, 212 research deselected |
| Isolated optional Bayesian panel | 82 passed |
| Core, I/O, CLI, rooting and inference MRP regressions | 766 passed, 1 opt-in performance test skipped |
| Final CTMC model-ownership change | 282 focused tests passed, 2 optional skips; 35 analytic simulation references and 13 discrete CLI tests passed |
| Additional legacy continuation contracts | 5 passed, including both entry points after a captured interrupted nonlinear sweep |
| Clean wheel | All 78 exports load with optional backends forbidden; installed-package legacy continuation passes in the optional environment |
| Documentation and lint | Isolated Zensical build, published source link, F/I lint and whitespace checks passed |

The full PCM run used the four disjoint file lists in `test_shards.json`. One
assertion initially expected a function export from the removed private package
registry. It now checks the public export against its actual owning module and
passes its targeted rerun. The initial failure and correction are both retained
in `logs`; it was not a numerical failure. The final CTMC model split was then
checked with the affected inference, simulation, analytic-reference and CLI
panels rather than repeating unrelated long posterior integrations.

`ast_comparison.json` identifies 48 relocated modules with identical executable
ASTs after excluding imports, docstrings and removed standalone demonstrations.
It also confirms that all five extracted CTMC model definitions and the threshold
result class retain their original executable ASTs. Reviewed differences comprise
the generic validator rename, identical input-wrapper removal, result/model
extraction, checkpoint I/O and compatibility checks, ensemble corrections, and
experimental placeholder removal. Their numerical and ownership contracts are
covered by the tests above.

`differential.json` records exact equality and baseline value hashes for seeded
continuous/discrete simulation, continuous/CTMC fitting, PGLS and threshold
sampling at 8 and 64 tips. Public parameter names, defaults and annotation types
are preserved. The printed `aic_table` annotation now shows the relocated
`PCMModelResult` module path; this is the same class exposed by the public API.

`performance.json` and the four raw timing records cover two alternating
original/current process pairs with single-thread BLAS/OMP, one warmup and five
timed calls per case. The largest median runtime increase is **3.4%** and the
largest Python allocation increase is **2.4%**. No measured increase exceeds the
10% investigation threshold. These are local, short workloads, including short
threshold chains; they do not establish posterior precision or general speed
advantages. Whole-process peak RSS is recorded separately from Python allocation
peaks. No numerical tolerances or scientific checks were relaxed.

## Remaining boundaries and commit readiness

No cleanup regression remains that should block review and committing. The
existing optional-backend requirement, exact checkpoint environment requirement,
short-chain convergence limitations and unsupported research methods remain
explicit. The 212 research-only tests were collected but not executed in this
pass. Existing external reference fixtures are acceptance evidence; no new R
fitting run or claim of superiority over R is made.

`file_manifest.json` inventories the snapshot-relative changes and their hashes,
including the five required paths outside PCM: inference MRP, the CLI lazy-import
test, the working PGLS notebook import, and the canonical/published threshold
source link. Drawing and annotation files, unrelated inference changes and
historical artifacts are unchanged relative to the snapshot. `commit_candidates.json`
lists all pending PCM source/test paths separately from the exact cleanup delta,
so pre-existing untracked implementation files can be included when preparing the
later commits. Review the suggested sequence above before staging. The Git index
matches its pre-cleanup snapshot byte-for-byte; nothing was staged or committed.

The MRP path belongs to the pending inference relocation. Include its one-line
Sankoff import update with that inference change when ordering commits. The
snapshot-relative manifest identifies this small dependency without treating the
rest of the inference implementation as part of the PCM cleanup.
