"""Shared introductions and example arguments for annotation discovery/help."""

# Examples use generated specifications and built-in tree features.
METHOD_HELP = {
    "node-pies": (
        "display proportions at nodes",
        "--data probabilities --size 18 --cmap Set2 --id states",
    ),
    "edge-pies": (
        "display proportions at edge midpoints",
        "--data probabilities --size 18 --cmap Set2 --id states",
    ),
    "node-bars": (
        "display node-height intervals",
        "--bar-min 0 --bar-max height --color steelblue",
    ),
    "tip-paths": (
        "connect tips to a track or feature-defined positions",
        "--depth 70 --color-feature name --cmap Set2 --id paths",
    ),
    "node-labels": ("add text labels at nodes", "--labels idx --show internal"),
    "edge-labels": (
        "add text labels at edge midpoints",
        '--labels support --labels-format "{:.0f}"',
    ),
    "node-markers": (
        "add markers at nodes",
        "--show internal --size 10 --color steelblue",
    ),
    "edge-markers": (
        "add markers at edge midpoints",
        "--show internal --marker s --size 8",
    ),
    "tip-text": ("add text beside tips", "--labels name --italic --offset-depth 15"),
    "tip-markers": (
        "add markers beside tips",
        "--marker s --size 10 --color steelblue",
    ),
    "tip-tiles": (
        "add colored tiles beside tips",
        "--color-feature name --cmap Set2 --id groups",
    ),
    "tip-bars": ("add bars beside tips", "--data dist --color steelblue --id bars"),
    "edges": ("overlay selected edges", "--show internal --color crimson --width 3"),
    "legend": ("add a legend for an earlier layer", "--source groups"),
    "color-scale": ("add a color scale for an earlier layer", "--source values"),
    "tree-scale": ("add a scale axis for the tree", '--label "Branch length"'),
    "mark-scale": ("add a scale axis for an earlier layer", "--source bars"),
}

METHOD_DETAILS = {
    "node-pies": [
        "Display probability vectors or proportions at selected nodes; "
        "default shows all.",
        "Read component order from feature metadata; scalar rows expand to (p, 1-p).",
        "Selected values must be finite, nonnegative, and sum to one; no "
        "normalization.",
        "Colors describe categories, not nodes. Use --id with legend --source.",
    ],
    "edge-pies": [
        "Place supplied child-indexed proportions at edge midpoints; default shows all",
        "ordinary edges. These values do not estimate state durations along branches.",
        "Feature metadata supplies component order. Selected rows must sum to one.",
        "Equal rows remain separate; --show root requires a drawn stem and root data.",
        "Use --id with legend --source to explain category colors.",
    ],
    "node-bars": [
        "Display intervals with absolute lower and upper node-height endpoints.",
        "Supply --bar-min and --bar-max as features, numbers, or node-indexed values.",
        "Default selects internal nodes and the root; thickness uses "
        "tree-spacing units.",
        "Requires a linear layout and branch lengths. Bounds must be ordered at every",
        "node. These bars display supplied intervals; they do not infer uncertainty.",
    ],
    "tip-paths": [
        "Connect selected tips to a track or absolute feature-defined "
        "endpoint positions.",
        "Use --spans and --ends for data coordinates, or --depth for a "
        "pixel-length track.",
        "Adjust curvature and pixel offsets; default shows all tips. "
        "Rectangular layouts",
        "only. Mapped colors support legends and color scales, but not mark scales.",
    ],
    "node-labels": [
        "Label selected nodes using a feature or explicit values; defaults to indices.",
        "Format values and adjust text color, angle, and position independently",
        "of the labels already present in the drawing.",
    ],
    "edge-labels": [
        "Label edge midpoints using child-node features or explicit values.",
        "Default selection labels internal edges and avoids duplicate equal support",
        "at a bifurcating root; explicit selection overrides that support filtering.",
        "Use --show root for a drawn root stem; --show all selects ordinary edges.",
    ],
    "node-markers": [
        "Place markers at selected nodes to highlight clades or display features.",
        "Control marker shape and size; map a feature to colors with --color-feature.",
    ],
    "edge-markers": [
        "Place markers at selected edge midpoints using child nodes to identify edges.",
        "Use marker shape, size, and feature-based colors to display edge attributes.",
        "Use --show root for a drawn root stem; --show all selects ordinary edges.",
    ],
    "tip-text": [
        "Add a text track beside tips using names, another feature, or values.",
        "Adjust typography and offsets to display additional information alongside",
        "the drawing's existing tip labels.",
    ],
    "tip-markers": [
        "Place markers beside selected tips, optionally aligned into a shared track.",
        "Map a feature to colors or sizes to compare traits across taxa.",
    ],
    "tip-tiles": [
        "Add a tile track beside selected tips, colored uniformly or by a feature.",
        "Give the layer an --id to reference its categories in a later legend,",
        "or its numeric color mapping in a color-scale layer.",
    ],
    "tip-bars": [
        "Draw bars beside selected tips with lengths determined by --data values",
        "or a numeric feature. Adjust track depth and offset to place the bars.",
        "Give the layer an --id to add a matching numeric axis with mark-scale.",
    ],
    "edges": [
        "Overlay selected branches to highlight clades or display edge features.",
        "Control color, width, opacity, and line styling; all edges are selected",
        "by default, with --show or --nodes restricting the overlay.",
    ],
    "legend": [
        "Describe a categorical color mapping from an earlier annotation layer.",
        "Use --source with that layer's --id to retain its category labels and colors.",
        "Adjust legend placement, markers, and text without redefining the mapping.",
    ],
    "color-scale": [
        "Display the numeric color mapping of an earlier annotation layer.",
        "Use --source with that layer's --id; the source must carry a numeric map.",
        "Customize scale placement, ticks, and labels to explain the mapped values.",
    ],
    "tree-scale": [
        "Add an axis showing the tree's branch-length or depth coordinates.",
        "Customize units, ticks, labels, and placement to explain the tree scale.",
        "This scale targets the tree directly and requires no source annotation.",
    ],
    "mark-scale": [
        "Add a numeric axis for a compatible earlier annotation, such as tip bars.",
        "Use --source with that layer's --id so ticks follow its data coordinates.",
        "Customize axis placement and labels to explain the annotation's units.",
    ],
}
