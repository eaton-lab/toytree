#!/usr/bin/env python

"""Resolve draw arguments into a caller-independent TreeStyle.

Individual validators return expanded values and are also used by annotation
entrypoints. Only this orchestrator updates the drawing's working style.
"""

from typing import Any, Mapping, TypeVar

from toytree.core.style_base import TreeStyle
from toytree.drawing.src.validation.validate_data import (
    validate_admixture_edges,
    validate_colors,
    validate_hover,
    validate_labels,
    validate_markers,
    validate_mask,
    validate_numeric,
)
from toytree.drawing.src.validation.validate_edge_labels import validate_edge_labels
from toytree.drawing.src.validation.validate_edges import (
    validate_edge_align_style,
    validate_edge_style,
)
from toytree.drawing.src.validation.validate_node_labels import (
    validate_node_labels_style,
)
from toytree.drawing.src.validation.validate_nodes import validate_node_style
from toytree.drawing.src.validation.validate_tips import validate_tip_labels_style

ToyTree = TypeVar("ToyTree")
NON_VALIDATED = [
    "height",
    "width",
    "edge_type",
    "tip_labels_align",
    "use_edge_lengths",
    "root_stem",
    "scale_bar",
    "padding",
    "xbaseline",
    "ybaseline",
    # "admixture_edges",
    # "fixed_order",
    # "fixed_position",
]


def get_dict(kwargs: Mapping[str, Any], name: str) -> Any:
    """Return user value if provided (not None) else BaseStyle value.

    This is necessary because the key is usually present and mapped to
    a value of None, but we want {} returned if the value is None.
    """
    return kwargs[name] if kwargs.get(name) is not None else {}


def validate_style(tree: ToyTree, style: TreeStyle, **kwargs) -> TreeStyle:
    """Validate style arguments to ToyTree.draw() before creating Mark.

    The TreeStyle is a copy from the ToyTree and kwargs arguments are
    user args to the .draw() function which override the TreeStyle
    defaults. This expands arguments into values and checks the size
    and type. Many of the functions within are also used in annotations.

    Note
    ----
    This function is only used in `ToyTree.draw`. By contrast,
    `toytree.annotation` only calls the validation funcs within this.

    Parameters
    ----------
    tree: ToyTree
        ...
    style: TreeStyle
        A base or modified TreeStyle dict.
    **kwargs: Dict[str, Any]
        A dict with any user-supplied style arguments to draw_toytree.
    """
    from toytree.utils.src.layout_validation import normalize_layout

    layout = kwargs.get("layout")
    style.layout = normalize_layout(style.layout if layout is None else layout)

    # validate node settings
    style.node_mask = validate_mask(tree, tree_style=style, style=kwargs)
    style.node_sizes = validate_numeric(
        tree, key="node_sizes", size=tree.nnodes, tree_style=style, style=kwargs
    )
    style.node_markers = validate_markers(
        tree, key="node_markers", size=tree.nnodes, tree_style=style, style=kwargs
    )
    style.node_hover = validate_hover(
        tree, key="node_hover", size=tree.nnodes, tree_style=style, style=kwargs
    )
    style.node_labels = validate_labels(
        tree, key="node_labels", size=tree.nnodes, tree_style=style, style=kwargs
    )
    style.node_colors, node_fill_color = validate_colors(
        tree, key="node_colors", size=tree.nnodes, tree_style=style, style=kwargs
    )
    if node_fill_color is not None:
        style.node_style.fill = node_fill_color

    labels = kwargs.get("edge_labels")
    mask = kwargs.get("edge_mask")
    style.edge_labels, style.edge_mask = validate_edge_labels(
        tree,
        style.edge_labels if labels is None else labels,
        style.edge_mask if mask is None else mask,
        tree.nnodes,
    )

    # validate edge settings
    from toytree.color import ToyColor
    from toytree.drawing.src.geometry.root_stem import has_short_vector

    for key, fallback in (
        ("edge_widths", style.edge_style.stroke_width),
        ("edge_colors", style.edge_style.stroke),
    ):
        fallback = (
            kwargs.get("edge_style", {}).get(
                "stroke" if key == "edge_colors" else "stroke-width", fallback
            )
            if kwargs.get("edge_style")
            else fallback
        )
        value = kwargs.get(key, getattr(style, key))
        if (
            key == "edge_colors"
            and value is not None
            and not isinstance(value, (str, dict))
        ):
            if not (isinstance(value, tuple) and value and isinstance(value[0], str)):
                expanded = ToyColor.color_expander(value)
                if (
                    not isinstance(expanded, ToyColor)
                    and len(expanded) == tree.nnodes - 1
                ):
                    kwargs[key] = list(expanded) + [ToyColor(fallback)]
        elif has_short_vector(value, tree.nnodes):
            kwargs[key] = list(value) + [fallback]
    style.edge_widths = validate_numeric(
        tree, key="edge_widths", size=tree.nnodes, tree_style=style, style=kwargs
    )
    style.edge_colors, edge_stroke = validate_colors(
        tree, key="edge_colors", size=tree.nnodes, tree_style=style, style=kwargs
    )
    if edge_stroke is not None:
        style.edge_style.stroke = edge_stroke

    # validate tip settings. Override tip_labels=None with tip_labels="name"
    style.tip_labels = validate_labels(
        tree, key="tip_labels", size=tree.ntips, tree_style=style, style=kwargs
    )
    style.tip_labels_angles = validate_numeric(
        tree, key="tip_labels_angles", size=tree.ntips, tree_style=style, style=kwargs
    )
    style.tip_labels_colors, tip_fill_color = validate_colors(
        tree, key="tip_labels_colors", size=tree.ntips, tree_style=style, style=kwargs
    )
    if tip_fill_color is not None:
        style.tip_labels_style.fill = tip_fill_color

    # validate style dictionaries
    style.node_style = validate_node_style(
        tree, style.node_style, **get_dict(kwargs, "node_style")
    )
    style.edge_style = validate_edge_style(
        tree, style.edge_style, **get_dict(kwargs, "edge_style")
    )
    style.node_labels_style = validate_node_labels_style(
        tree, style.node_labels_style, **get_dict(kwargs, "node_labels_style")
    )
    style.edge_labels_style = validate_node_labels_style(
        tree, style.edge_labels_style, **get_dict(kwargs, "edge_labels_style")
    )
    style.edge_align_style = validate_edge_align_style(
        tree, style.edge_align_style, **get_dict(kwargs, "edge_align_style")
    )
    style.tip_labels_style = validate_tip_labels_style(
        tree, style.tip_labels_style, **get_dict(kwargs, "tip_labels_style")
    )

    style.admixture_edges = validate_admixture_edges(tree, style=kwargs)

    # set remaining key:val that do not have validators
    for key in NON_VALIDATED:
        val = kwargs.get(key, None)
        if val is not None:
            setattr(style, key, val)
    # for key, val in kwargs.items():
    #     if key in NON_VALIDATED:
    #         if val is not None:
    #             setattr(style, key, val)
    return style
