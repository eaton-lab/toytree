# Root CLI and API hardening — 2026-10-21

The focused starting baseline passed 137 tests. The work preserves MAD's
objective and placement, DLC's reconciliation costs and tie rules, and midpoint's
diameter criterion. Existing independent scientific checks remain in place.

## Contracts

- CLI score storage is opt-in. Python MAD retains `store_scores=True`; Python
  DLC retains `store_scores=False`. Disabled storage never creates or deletes
  score fields. Score collisions include metadata-only declarations.
- `prefix` and explicit overwrite apply to the method's two score names.
  Overwrite removes prior values and metadata before writing new edge-owned
  diagnostics. Weights are descriptive, not posterior probabilities.
- CLI selectors use the shared data resolver. Restricted MAD tracks leaf
  identity through unrooting, including duplicate tip names.
- Argument-only checks precede input reads; reconciliation inputs and score
  collisions are checked before candidate scoring. Schemas require neither
  tree input nor scientific imports.
- Root/unroot edits use owned working trees. The shared atomic-edit wrapper
  refreshes caches before committing, so late refresh failures cannot modify
  the caller. No-op in-place unrooting avoids unnecessary copies, preserving
  the existing NNI walk copy/update contract.
- Custom edge values distinguish explicit null/NaN from absent attributes.
  Missing basal support retains its existing fallback rule. Conflicting basal
  annotations cannot both survive as one unrooted edge.
- Finite basal sums and root paths are checked. Clock CV uses scaled moments,
  retaining MAD's sample and DLC's population convention.
- CLI publication uses the existing atomic publisher. Statistics follow
  successful output; scientific warnings are independent of `--stats`.

## Reproduction

Use the `toytree-dev` environment with `OPENBLAS_NUM_THREADS=1`.

```bash
python -m pytest -q tests/mod tests/distance \
  tests/cli/test_cli_root.py tests/cli/test_root_discovery_safety.py \
  tests/cli/test_cli_lazy_imports.py tests/cli/test_cli_subcommand_prefix.py \
  tests/cli/test_cli_shared_flag_help.py tests/infer/test_dlc_reconcile.py \
  tests/io tests/core/test_metadata_ownership.py tests/core/test_feature_metadata.py \
  tests/cli/test_compact_metadata_exchange.py tests/cli/test_tree_transport.py \
  tests/cli/test_metadata_transport_policy.py tests/cli/test_cli_documentation.py
python docs/nb_to_md.py rooting mod-rooting-mad mod-rooting-dlc
python docs/cli_docs.py
python -m zensical build -f mkdocs.yml
python docs/cli_docs.py --links site
```

The expanded score-safety suite includes raw and metadata-only collisions,
existing user tuples and large integers, both ownership kinds, prefixes,
overwrite, invalid controls, NumPy Booleans, probability state order,
duplicate-name restricted selection, sparse and explicit missing attributes,
finite extreme CV values, and injected late refresh failures. CLI tests execute
all 13 help examples with compatible fixture trees and mapping tables.

The first broad run exposed two issues: an extra copy/missing refresh in the NNI
walk contract, and a new injection test using an unrooted no-op fixture. Both
were corrected; existing NNI assertions were retained. The initial notebook
attempt could not start Jupyter sockets in the sandbox; execution succeeded with
local socket access. No notebook cells or scientific assertions were skipped.

All three changed notebooks executed successfully (20 code cells total) and
regenerated their published pages. Documentation builds successfully; 408 guide,
asset, incoming, and help links pass. The focused late regression checks passed
165 tests, the final score-safety file passed 46 tests, and the CLI discovery and
executable-help file passed 34 tests. These runs overlap and are not additive.

The final broad run passed **1,706 tests** in 229.87 seconds, including the
executed documentation workflow fixtures. Eight threshold-mixing warnings came
from the existing PCM metadata round-trip fixtures. The subsequent focused
runs above verify the final explicit-missing-value cases, probability metadata,
late refresh injection, and newly enumerated help examples. Ruff and diff
whitespace checks pass for the changed implementation and tests.
