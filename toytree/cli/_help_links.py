"""Workflow destinations shared by lightweight CLI help builders."""

DOCS_URL = "https://eaton-lab.org/toytree/"

WORKFLOWS = {
    "io": "cli-trees/#export-for-other-tools",
    "rtree": "cli-trees/#generate-trees-and-rates",
    "root": "cli-trees/#root-and-subset",
    "collapse": "cli-trees/#collapse-internal-branches",
    "prune": "cli-trees/#prune-or-extract-a-clade",
    "relabel": "cli-trees/#rename-node-labels",
    "view": "cli-trees/#preview-an-intermediate",
    "set-data": "cli-data/#edit-one-feature",
    "set-node-data": "cli-data/#edit-one-feature",
    "load-data": "cli-data/#load-values-and-declare-interpretation",
    "get-data": "cli-data/#inspect-values-and-metadata",
    "get-node-data": "cli-data/#inspect-values-and-metadata",
    "draw": "cli-figures/#save-a-drawing",
    "render": "cli-figures/#compose-and-replay-a-figure",
    "annotate": "cli-figures/#compose-and-replay-a-figure",
    "annotate node-markers": "cli-figures/#select-nodes-and-edges",
    "annotate edge-markers": "cli-figures/#select-nodes-and-edges",
    "annotate node-pies": "cli-figures/#show-ancestral-probabilities",
    "annotate edge-pies": "cli-figures/#show-ancestral-probabilities",
    "annotate node-bars": "cli-figures/#intervals-and-tip-paths",
    "annotate tip-paths": "cli-figures/#intervals-and-tip-paths",
    "anc-state": "cli-analysis/",
    "anc-state ctmc": "cli-analysis/#reconstruct-a-categorical-trait",
    "anc-state continuous": "cli-analysis/#reconstruct-a-continuous-trait",
    "anc-state conjunctive": "cli-analysis/#export-branch-groups-for-hyphy",
    "distance": "cli-analysis/#compare-trees",
    "make-ultrametric": "cli-analysis/#align-tips-or-fit-a-time-tree",
    "consensus": "cli-analysis/#summarize-a-tree-collection",
}


def workflow_help(command):
    """Link each command or method to its workflow, keeping imports lightweight."""
    destination = WORKFLOWS.get(command, WORKFLOWS[command.split()[0]])
    return (
        "\n\nWorkflow and example inputs\n---------------------------\n"
        f"{DOCS_URL}{destination}"
    )
