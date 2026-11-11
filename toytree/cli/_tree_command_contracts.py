"""Lightweight discovery contracts for tree editing and comparison commands."""

PUBLICATION = {
    "stdout": "Omitted output or '-' writes the complete result to stdout.",
    "diagnostics": "stderr",
    "files": (
        "Validate destination before reading trees; serialize completely, then "
        "replace atomically."
    ),
    "same_path": (
        "Input and output may be the same path; failure preserves the existing file."
    ),
}

SELECTORS = {
    "forms": ["name", "integer index", "idx:integer", "name:text", "~regex"],
    "resolution": "Resolve against the original tree; overlapping matches count once.",
    "numeric_names": "Bare integers select indices; use name: for numeric names.",
    "syntax": (
        "Validate nonempty selectors, explicit index syntax, and regular "
        "expressions before reading trees."
    ),
    "unmatched": "error",
}

CONTRACTS = {
    "collapse": {
        "publication": PUBLICATION,
        "selectors": SELECTORS,
        "selection": {
            "required_any": ["nodes", "min_support", "min_dist"],
            "combination": "union",
            "threshold_comparison": "strictly less than; omitted thresholds disabled",
            "support": (
                "Finite threshold in stored units; missing support does not match."
            ),
            "distance": "Finite nonnegative threshold.",
            "eligible": "Non-root internal nodes; explicit tips/root are errors.",
            "empty_result": "Return unchanged tree.",
        },
        "preservation": (
            "Keep tip order, root-to-tip distances, stem and surviving "
            "metadata; discard removed-node data. Pairwise tip distances may "
            "change."
        ),
    },
    "prune": {
        "publication": PUBLICATION,
        "selectors": SELECTORS,
        "selection": {
            "required_exactly_one": ["nodes", "drop", "clade"],
            "nodes": (
                "Keep individual nodes and their connecting structure, not all "
                "descendants."
            ),
            "drop": (
                "Remove selected tips; reject internal nodes/root or removal of "
                "every tip."
            ),
            "clade": "Keep all descendants of the selected nodes' common ancestor.",
        },
        "dependencies": {
            "require_root": "keep/drop only",
            "not_preserve_dists": "keep/drop only",
        },
        "preservation": (
            "Keep relative tip order and surviving metadata. Keep/drop preserve "
            "retained distances unless disabled; removed data are discarded."
        ),
        "root": (
            "Keep/drop use the common ancestor unless require_root; stem is "
            "zero unless include_stem retains its original incoming length."
        ),
    },
    "relabel": {
        "publication": PUBLICATION,
        "selectors": SELECTORS,
        "selection": (
            "Default tips only, intersected with nodes; an empty eligible "
            "selection is an error."
        ),
        "required": "At least one mapping or text transformation.",
        "dependencies": {
            "delim_idxs": "delim",
            "delim_join": "delim",
            "allow_unmatched": "imap",
        },
        "mapping": (
            "Load headerless TSV once; validate its structure and selector "
            "syntax before reading trees. Match tip mappings against original "
            "names; unmatched mappings require allow_unmatched. Reject "
            "conflicting overlapping mappings."
        ),
        "transform_order": [
            "split/select/join",
            "strip",
            "stripleft",
            "prepend",
            "append",
            "italic",
            "bold",
            "mapping override",
        ],
        "tree_checks": (
            "Check matches, delimiter parts, selected replacements, optional "
            "unique tip names, and name metadata before publication."
        ),
        "preservation": (
            "Only selected names change; retain topology, lengths, support and "
            "other features."
        ),
    },
    "consensus": {
        "publication": PUBLICATION,
        "input": (
            "Read all source trees; target uses first-tree conventions. Source "
            "and target cannot both use stdin."
        ),
        "dependencies": {
            "target": "excludes min_freq",
            "ultrametric": "requires target",
            "conditional": (
                "requires edge features after ownership resolution; excludes "
                "ultrametric"
            ),
        },
        "features": (
            "Require nonempty names before reading input; duplicates are "
            "deduplicated. Validate numeric interpretation and node/edge "
            "ownership against the trees."
        ),
        "inference": (
            "Inclusive frequency cutoff [0, 1], default 0; support fractions; "
            "tied incompatible splits collapse."
        ),
        "mapping": (
            "Normal mapping unroots target; ultrametric mapping retains root. "
            "Target lengths are annotated, not replaced."
        ),
        "tree_checks": (
            "Identical unique nonempty tip sets; ultrametric mode requires "
            "rooted ultrametric sources."
        ),
    },
    "distance": {
        "publication": PUBLICATION,
        "input": (
            "Two trees; second required except for discovery. First may be "
            "implicit stdin; both cannot use stdin. Collections use the first "
            "tree with a warning."
        ),
        "dependencies": {
            "normalize": "only metrics advertising normalization support",
            "similarity": "quartet or quartet-all",
            "quartet_metric": "quartet only",
            "max_quartets": "quartet or quartet-all; positive integer",
        },
        "formatting": (
            "Validate a single-number printf float format before reading trees; "
            "JSON bypasses text formatting."
        ),
        "json": (
            "Undefined quartet scores become null; counts are integers; reject "
            "unexpected nonfinite results."
        ),
        "quartet_limit": (
            "Check n choose 4 against max_quartets before enumeration; default "
            "1000000."
        ),
        "tree_checks": (
            "Identical unique nonempty tip sets; metric-specific topology and "
            "length checks remain required."
        ),
        "discovery": (
            "list optionally uses JSON and output without reading trees or "
            "importing scientific implementations."
        ),
    },
}
