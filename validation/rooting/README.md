# Rooting validation

Checked on 2026-10-07 with the working implementation and Python environment
used to execute the six rooting tutorials.

## What was checked

The focused tests in [test_rooting_hardening.py](../../tests/mod/test_rooting_hardening.py)
use named tips and tip-defined splits so that changes in node indices cannot
masquerade as changes in relationships.

- **Midpoint and balanced midpoint:** the largest root-to-tip distance is checked
  against half the independently measured tree diameter. Both interfaces locate
  the same tree center, including examples with zero-length edges.
- **MAD:** candidate scores and the selected optimum are compared with an
  independent calculation that explicitly roots each candidate edge and
  numerically minimizes pairwise ancestor deviation. Alternative initial roots
  give the same inferred placement. Zero-length edges, tied perfect candidates,
  and unsupported polytomies are covered.
- **Gene-tree rooting:** a hand-worked duplicated-copy example checks duplication,
  loss, and extra-lineage counts. Weighted scores and all-zero-weight ties are
  checked separately. The existing reconciliation tests add independent small
  examples for the event counts.
- **Preservation:** named tip-to-tip distances and custom branch tags are checked
  after rerooting and unrooting. Tests cover the two portions of a basal edge,
  explicit root-distance endpoints, copy behavior, and in-place results.
- **Failure behavior:** invalid lengths, distances, tolerances, weights, and
  species mappings are rejected. Failed in-place operations, including failure
  in a later member of a MultiTree, leave the input trees unchanged.

These are deterministic correctness checks, not a study of biological accuracy
under every rate or gene-family model. MAD score weights and DLC tied-candidate
weights are not calibrated uncertainty estimates. The reconciliation criterion
is ToyTree's LCA-based scoring scheme, not the complete DLCpar algorithm.

## Reproduce

From the repository root:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest   tests/mod tests/infer/test_dlc_reconcile.py tests/cli/test_cli_root.py -q
```

Result: **325 passed**. This includes the existing rooting, modification,
reconciliation, and root-command tests as well as the new focused checks.

All six canonical notebooks in `docs/src` were executed successfully:
`rooting`, `mod-rooting-outgroup`, `mod-rooting-midpoint`,
`mod-rooting-mad`, `mod-rooting-dlc`, and `mod-rooting-data`.
The generated documentation builds successfully. The 199 local article links
and retained older rooting anchors resolve in the built site.

## Methods references

- Farris (1972), [Estimating phylogenetic trees from distance matrices](https://doi.org/10.1086/282802).
- Tria, Landan, and Dagan (2017), [Phylogenetic rooting using minimal ancestor deviation](https://doi.org/10.1038/s41559-017-0193).
- Wu et al. (2014), [Most parsimonious reconciliation in the presence of gene duplication, loss, and deep coalescence using labeled coalescent trees](https://doi.org/10.1101/gr.161968.113).
- Czech, Huerta-Cepas, and Stamatakis (2017), [A critical review on the use of support values in tree viewers and bioinformatics toolkits](https://doi.org/10.1093/molbev/msx055).

## CLI and score storage hardening

See [the October 21 validation record](cli-hardening.md) for collision handling,
shared selectors, sparse edge values, atomic edits, discovery, and executed CLI
and notebook examples. The scientific objectives and independent checks above
remain unchanged.
