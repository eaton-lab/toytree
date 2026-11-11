#!/usr/bin/env python

"""Expand drawing data and feature mappings into validated arrays."""

from collections.abc import Mapping as ABCMapping
from copy import deepcopy
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, TypeVar, Union

import numpy as np
import toyplot

from toytree.color import ToyColor
from toytree.core.style_base import NodeLabelStyle, NodeStyle, TreeStyle
from toytree.data._src.map_colors import get_color_mapped_feature
from toytree.data._src.map_values import (
    _get_raw_numeric_feature,
    get_range_mapped_feature,
)
from toytree.drawing.src.validation.validate_utils import check_arr
from toytree.network.src.parse_network import AdmixtureEvent
from toytree.utils import ToyColorError, ToytreeError

ToyTree = TypeVar("ToyTree")
Color = TypeVar("Color", str, tuple, np.ndarray)

__all__ = [
    "validate_mask",
    "validate_numeric",
    "validate_markers",
    "validate_colors",
    "validate_hover",
    "validate_labels",
    # "validate_style",
    # "validate_node_markers",
    # "validate_node_hover",
    # "validate_node_style",
]


_COLOR_MAP_DICT_ALLOWED_KEYS = frozenset(
    {
        "feature",
        "cmap",
        "domain_min",
        "domain_max",
        "nan_value",
        "reverse",
    }
)


def _coerce_color_mapping_dict(
    colors: ABCMapping[str, Any],
    *,
    tips_only: bool,
) -> dict[str, Any]:
    """Return validated kwargs for explicit dict-format feature color mapping."""
    if "tips_only" in colors:
        raise ToytreeError(
            "Dict-format color mapping does not accept 'tips_only'; "
            "it is inferred from draw or annotation context."
        )

    unknown = set(colors) - _COLOR_MAP_DICT_ALLOWED_KEYS
    if unknown:
        allowed = ", ".join(sorted(_COLOR_MAP_DICT_ALLOWED_KEYS))
        unknown_str = ", ".join(sorted(unknown))
        raise ToytreeError(
            f"Dict-format color mapping got unsupported keys: {unknown_str}. "
            f"Allowed keys: {allowed}."
        )

    if "feature" not in colors:
        raise ToytreeError("Dict-format color mapping requires a 'feature' key.")

    feature = colors["feature"]
    if not isinstance(feature, str):
        raise ToytreeError(
            "Dict-format color mapping requires 'feature' to be a string."
        )

    return {
        "feature": feature,
        "cmap": colors.get("cmap"),
        "domain_min": colors.get("domain_min"),
        "domain_max": colors.get("domain_max"),
        "nan_value": colors.get("nan_value"),
        "reverse": colors.get("reverse", False),
        "tips_only": tips_only,
    }


def validate_mask(
    tree: ToyTree,
    tree_style: Optional[TreeStyle] = None,
    style: Optional[Mapping[str, Any]] = None,
) -> np.ndarray:
    """Return a draw-ready boolean array controlling shown nodes.

    Accepted values for ``style['node_mask']`` (simple to complex):
    - ``False``: show all nodes.
    - ``True``: hide all nodes.
    - ``(show_tips, show_internal, show_root)`` tuple.
    - boolean array in node idx order where True means show.
    """
    # get user value or, if None, use style base value
    mask = style.get("node_mask")
    if mask is None:
        if isinstance(tree_style, TreeStyle):
            mask = getattr(tree_style, "node_mask")

    # default None masks tip Nodes and shows internal + root
    if mask is None:
        mask = (0, 1, 1)

    # mask=True means mask all Nodes, so return all False.
    if mask is True:
        mask = np.repeat(False, tree.nnodes)

    # mask=False means show all Nodes, so return all True
    elif mask is False:
        mask = np.repeat(True, tree.nnodes)

    # special tuple arg (show_tips, show_internal, show_root)
    elif isinstance(mask, tuple):
        mask = tree.get_node_mask(
            show_tips=mask[0],
            show_internal=mask[1],
            show_root=mask[2],
        )

    # else custom. Check size and type and return as an array.
    mask = check_arr(mask, "node_mask", tree.nnodes, np.bool_)
    return mask


def validate_numeric(
    tree: ToyTree,
    key: str,
    size: int,
    tree_style: Optional[TreeStyle] = None,
    style: Optional[Mapping[str, Any]] = None,
) -> np.ndarray:
    """Set node_sizes to ndarray[float].

    Union[float, Sequence[float]],

    None: sizes all set to 0 (at rendering they are not drawn)
    int: sizes all set to same.
    Sequence[int] = sizes in Node idx order.
    tuple[str, Tuple] = sizes mapped to range by feature value
    """
    # get values from user values
    values = style.get(key)

    # or, get values from TreeStyle
    if values is None:
        if isinstance(tree_style, TreeStyle):
            values = getattr(tree_style, key)

    # expand value to a Series of sizes
    if values is None:
        # some return None to allow style args to override, others set
        # to zero so that zero is expanded as the value.
        if key in ["edge_widths", "tip_labels_angles"]:  # 'edge_opacity'
            return None
        values = 0
    if isinstance(values, (int, float)):
        values = np.repeat(values, size)

    elif isinstance(values, str):
        return _get_raw_numeric_feature(tree, values, tips_only=size == tree.ntips)

    if isinstance(values, tuple) and not values:
        raise ToytreeError(f"{key} cannot be an empty tuple.")
    if isinstance(values, tuple) and isinstance(values[0], str):
        if len(values) > 4:
            raise ToytreeError(
                f"{key} mapping requires "
                "(feature[, min_value[, max_value[, nan_value]]])."
            )
        feature, *args = values
        # defaults selected for marker sizes
        min_default = 2 if key == "edge_widths" else 5
        max_default = 5 if key == "edge_widths" else 20
        kwargs = dict(zip(("min_value", "max_value", "nan_value"), args))
        kwargs["min_value"] = kwargs.get("min_value", min_default)
        kwargs["max_value"] = kwargs.get("max_value", max_default)
        kwargs["nan_value"] = kwargs.get("nan_value", 0.0)
        kwargs["tips_only"] = True if size == tree.ntips else False
        return get_range_mapped_feature(tree, feature, **kwargs)

    # validate and return as ndarray
    return check_arr(values, key, size, (int, float, np.integer))


def validate_markers(
    tree: ToyTree,
    key: str,
    size: int,
    tree_style: Optional[TreeStyle] = None,
    style: Optional[Mapping[str, Union[int, Sequence[int]]]] = None,
) -> np.ndarray:
    """Set node_markers to ndarray[str] or ndarray[Marker].

    node_markers: Union[str, Sequence[str], toyplot.marker.Marker],
    """
    # get user value or style base value
    markers = style.get(key)

    # or tree_style
    if markers is None:
        if isinstance(tree_style, TreeStyle):
            markers = getattr(tree_style, key)

    if markers is None:
        markers = "o"
    if isinstance(markers, (str, toyplot.marker.Marker)):
        markers = np.repeat(markers, size)
    markers = check_arr(markers, key, size, (str, toyplot.marker.Marker))
    return markers


def validate_colors(
    tree: ToyTree,
    key: str,
    size: int,
    tree_style: Optional[TreeStyle] = None,
    style: Optional[Mapping[str, Any]] = None,
    *,
    color_mapping: dict | None = None,
) -> Tuple[Union[np.ndarray, None], Union[None, Color]]:
    """Set .node_colors to type=ndarray size=nnodes or None.

    If only one color was entered then store as style.fill.
    Only expand .node_colors into an array of size nnodes if there
    is variation among nodes.

    Explicit draw / annotation args can also use dict-format feature
    mapping, e.g. ``{"feature": "dist", "cmap": "BlueRed"}``.

    Args
    ----
    None: None. Node color will use node_style.fill
    str: set all as ToyColor(str) unless str is a feature name
    ndarray dtype: set all as ToyColor(ndarray)
    tuple w/ len > 2:
    tuple w/ len == 2:
    colormap: not supported. Use (feature, colormap)
    """

    def map_feature(feature, **kwargs):
        if color_mapping is None:
            return get_color_mapped_feature(tree, feature, **kwargs)
        from toytree.data._src.map_colors import _get_color_feature, _map_color_values

        tips_only = kwargs.pop("tips_only", False)
        values = _get_color_feature(tree, feature, tips_only)
        colors = _map_color_values(values, metadata=color_mapping, **kwargs)
        color_mapping["feature"] = feature
        return colors

    # get node_colors value, else get from TreeStyle, else None.
    colors = style.get(key)
    colors_from_explicit_style = colors is not None

    # if None then try to get from TreeSTyle
    if colors is None:
        if isinstance(style, TreeStyle):
            colors = getattr(style, key, None)
        elif tree_style is not None:
            colors = getattr(tree_style, key, None)

    # if None then Nodes will be colored by style.fill during render
    if colors is None:
        return None, None

    if colors_from_explicit_style and isinstance(colors, ABCMapping):
        kw = _coerce_color_mapping_dict(colors, tips_only=size == tree.ntips)
        return map_feature(**kw), None

    # do colormapping if colors is a str feature name
    if isinstance(colors, str) and (
        colors in tree.features or colors in tree.feature_metadata
    ):
        interpretation = tree.feature_metadata.get(colors, {})
        if (interpretation.get("state_labels") is not None
                or interpretation.get("type") in {"categorical", "probabilities"}):
            colors = (colors,)
        else:
            try:
                colors = ToyColor.color_expander(tree.get_node_data(colors))
            except ToyColorError:
                colors = (colors,)

    if isinstance(colors, tuple) and not colors:
        raise ToytreeError("Color mapping tuples require a feature name.")
    # special (feature, cmap), but not single color as tuple (0, 0, 1, 1).
    if isinstance(colors, tuple) and isinstance(colors[0], str):
        if not 1 <= len(colors) <= 5 or not colors[0]:
            raise ToytreeError(
                "Color mapping tuples accept "
                "(feature[, cmap[, domain_min[, domain_max[, nan_value]]]])."
            )
        feat = colors[0]
        kw = dict(cmap=None if len(colors) < 2 else colors[1])
        kw["domain_min"] = None if len(colors) < 3 else colors[2]
        kw["domain_max"] = None if len(colors) < 4 else colors[3]
        kw["nan_value"] = None if len(colors) < 5 else colors[4]
        kw["tips_only"] = size == tree.ntips
        return map_feature(feat, **kw), None

    # get user entered value as ToyColor or List[ndarray]
    # e.g., str, tuple, or ndarray[r,g,b,a] -> ToyColor
    # e.g., List[str], pd.Series[ToyColor], ndarray[void] -> List[ToyColor]
    colors = ToyColor.color_expander(colors)

    # if single color return None. The node_style validator will recognize
    # None and check orig node_color arg to override node_style.fill.
    if isinstance(colors, ToyColor):
        return None, colors

    # convert the List[ToyColor] to an ndarray of dtype np.void
    colors = check_arr(colors, key, size=size, ctype=np.void)
    return colors, None


def validate_hover(
    tree: ToyTree,
    key: str,
    size: int,
    float_format: str = "{:.12g}",
    tree_style: Optional[TreeStyle] = None,
    style: Optional[Mapping[str, Any]] = None,
) -> np.ndarray:
    """Return hover labels as an ``ndarray[str]`` in node idx order.

    Accepted values for ``node_hover``:
    - ``None`` or ``False``: disable hover labels.
    - ``True``: include a default set of node features.
    - ``str``: include one named feature.
    - ``Sequence[str]``: include multiple named features.
    """
    # get user value or style base value
    node_hover = style.get(key)

    # or from treestyle
    if node_hover is None:
        if isinstance(tree_style, TreeStyle):
            node_hover = getattr(tree_style, key)

    # None will not add hover (title) during rendering
    if node_hover is None:
        return None
    if node_hover is False:
        return None

    # True expands to a list of all features on hover.
    if node_hover is True:
        # get all features with default ones listed first
        default_features = ["idx", "dist", "support", "height"]
        non_default = list(set(tree.features) - set(default_features))
        features = default_features + non_default

    # str selects just one feature
    elif isinstance(node_hover, str):
        if node_hover not in tree.features:
            raise ToytreeError(f"feature {node_hover} not in tree.")
        features = [node_hover]

    # Series of features
    else:
        features = []
        for feature in node_hover:
            if feature not in tree.features:
                raise ToytreeError(f"feature {feature} not in tree.")
            features.append(feature)

    # build a multi-line string with feature {key: value} formatted.
    node_hover = {i: [] for i in tree}  # range(size)}
    for node in tree:
        for feature in features:
            val = getattr(node, feature, np.nan)
            if isinstance(val, float):
                val = str(float_format.format(val))
            else:
                val = str(val)
            node_hover[node].append(f"{feature}: {val}")
    # convert to idx ordered List[str]
    node_hover = ["\n".join(node_hover[i]) for i in tree]

    # validate and return as an array
    return check_arr(node_hover, key, size, str)


def validate_labels(
    tree: ToyTree,
    key: str,
    size: int,
    float_format: str = "{:.4g}",
    tree_style: Optional[TreeStyle] = None,
    style: Optional[Mapping[str, Any]] = None,
) -> Union[None, np.ndarray]:
    """Set labels to np.ndarray[str] or None.

    Default numeric formatting falls back to ordinary text for strings.
    Explicit format strings validate their one-value brace syntax and raise
    contextual errors for incompatible values. Callable formatters retain
    extra arguments and report the failing feature/node. Existing node/tip
    missing-value behavior is unchanged. None disables labels.

    node_labels: Union[None, bool, str, Sequence[str]],

    Args
    ----
    None: None
    False: None
    True: 'idx' int labels
    str: extract feature
    Series[Any: custom collection of the proper size.
    """
    # get user value or style base value
    labels = style.get(key)

    # or get from treestyle
    if labels is None:
        if isinstance(tree_style, TreeStyle):
            labels = getattr(tree_style, key)

    # Note: don't use 'is in' otherwise error w/ pd.Series type
    if labels is False:
        return None

    # Default None is OK for Node labels, but is "name" for tip labels
    if labels is None:
        return None

    # True: use idxs as labels
    if labels is True:
        if key == "tip_labels":
            labels = "name"
        else:
            labels = "idx"

    # str: extract feature as labels as an np.array
    if isinstance(labels, str):
        labels = tree.get_node_data(labels).values[:size]

    # Distinguish explicit formats from the permissive numeric default.
    explicit_format = False
    feature = labels if isinstance(labels, str) else None
    if isinstance(labels, tuple) and labels and isinstance(labels[0], str):
        feature, *formats = labels
        if formats:
            formatter, *args = formats
            if isinstance(formatter, str):
                from toytree.utils.src.label_format import validate_label_format

                validate_label_format(formatter, key)
                float_format = formatter
                explicit_format = True
            elif not callable(formatter):
                raise ToytreeError(
                    "Tuple label arguments require (feature, format_string) "
                    "or (feature, callable, *args)."
                )
        labels = tree.get_node_data(feature).values[:size]
        if formats and callable(formatter):
            converted = []
            for idx, value in enumerate(labels):
                try:
                    converted.append(formatter(value, *args))
                except Exception as exc:
                    raise ToytreeError(
                        f"{key} formatter failed for feature {feature!r} "
                        f"at node {idx}: {exc}"
                    ) from exc
            labels = converted

    # or, user entered a list, tuple, Series, array, etc.
    # which is checked and handled below.

    # float format numeric values, and convert to strings
    flabels = []
    for idx, label in enumerate(labels):
        try:
            flabel = float_format.format(label)
            flabels.append(str(flabel))
        except Exception as exc:
            if explicit_format:
                raise ToytreeError(
                    f"{key} format {float_format!r} failed for feature {feature!r} "
                    f"at node {idx}: {exc}"
                ) from exc
            if not isinstance(exc, (ValueError, TypeError)):
                raise
            slabel = str(label)
            if slabel == "nan":
                flabels.append("")
            else:
                flabels.append(slabel)

    # validate len and type and convert to an array
    labels = check_arr(flabels, key, size, str)
    return labels


def validate_labels_style(
    tree: ToyTree,
    style: NodeLabelStyle = None,
    **kwargs,
) -> TreeStyle:
    """Ensure tip labels are in px sizes and fill color as ToyColor.

    Parameters
    ----------
    tree:
        A ToyTree.
    style: Mapping
        A dict or SubStyle for Node label style.
    kwargs:
        user style changes.
    """
    if not isinstance(style, NodeLabelStyle):
        style = NodeLabelStyle()

    # update default style with user style args
    for key, val in kwargs.items():
        style[key] = val

    # ensure font-size is in px units
    size = toyplot.units.convert(value=style.font_size, target="px", default="px")
    style.font_size = f"{size:.12g}px"

    # convert fill to a ToyColor
    style.fill = ToyColor(style.fill)
    if style.fill_opacity is None:
        style.fill_opacity = 1.0
    return style


def validate_node_style(
    tree: ToyTree,
    style: NodeStyle = None,
    **kwargs,
) -> Union[NodeStyle, Dict]:
    """Ensure tip labels are in px sizes and fill color as ToyColor.

    Parameters
    ----------
    style: NodeStyle or None
        A NodeStyle object if validating a ToyTree, else None to get a
        default NodeStyle for validating an annotation.
    **kwargs:
        Any arguments accepted by node_style.
    """
    if not isinstance(style, NodeStyle):
        style = NodeStyle()

    # ToyTree drawing validation modifies values in NodeStyle dict.
    # update default style with user style args
    for key, val in kwargs.items():
        style[key] = val

    # convert stroke to ToyColor
    style.stroke = ToyColor(style.stroke)

    # convert fill to ToyColor
    style.fill = ToyColor(style.fill)

    # require opacity settings even though they are None by default
    if style.stroke_opacity is None:
        style.stroke_opacity = 1.0
    if style.fill_opacity is None:
        style.fill_opacity = 1.0

    # return as a NodeStyle object
    return style


def validate_admixture_edges(
    tree: ToyTree,
    **kwargs,
) -> List[Tuple]:
    """Return the aedges list with src,dest expanded to Nodes."""
    admixture_edges = kwargs["style"].get("admixture_edges")
    if admixture_edges is None:
        return []
    if not admixture_edges:
        return []

    # must be a list[AdmixtureEvent] or list[tuple[int,int]]
    if isinstance(admixture_edges, tuple):
        admixture_edges = [admixture_edges]
    elif isinstance(admixture_edges, AdmixtureEvent):
        admixture_edges = [admixture_edges]
    if not isinstance(admixture_edges, list):
        raise TypeError(
            "admixture_edges must be a list[AdmixtureEvent] or List[tuple[int,int]]"
        )

    # convert each one to a tuple (int, int, float, float, float, {}, str)
    aedges = []
    for idx, aedge in enumerate(admixture_edges):
        if isinstance(aedge, tuple):
            # create object
            aedge = AdmixtureEvent(
                src=aedge[0],
                dst=aedge[1],
                src_dist=None if len(aedge) < 3 else aedge[2][0],
                dst_dist=None if len(aedge) < 3 else aedge[2][1],
                style={} if len(aedge) < 5 else aedge[4],
                # label=None if len(aedge) < 4 else aedge[3],
                # gamma=None if len(aedge) < 6 else aedge[5],
            )
        else:
            aedge = deepcopy(aedge)
        aedges.append(aedge)

    # convert src and dist to node idxs
    for ae in aedges:
        if isinstance(ae.src, int):
            pass
        elif hasattr(ae.src, "idx"):
            ae.src = ae.src.idx
        else:
            ae.src = tree.get_mrca_node(*ae.src).idx
        if isinstance(ae.dst, int):
            pass
        elif hasattr(ae.dst, "idx"):
            ae.dst = ae.dst.idx
        else:
            ae.dst = tree.get_mrca_node(*ae.dst).idx
    return aedges
