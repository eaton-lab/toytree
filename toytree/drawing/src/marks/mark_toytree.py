#!/usr/bin/env python

"""A custom toyplot mark Class built from the toyplot Mark constructor.

The purpose of a Mark is to set the `domain` and `extents` of an
mark, so that it can be fit on coordinate axes. This object stores
this info along with the input Node coordinates and style args that
have already been checked for validity.
"""

from typing import List, Sequence, Tuple, Union

import numpy as np
import toyplot
import toyplot.text
from toyplot.mark import Mark

from toytree.drawing.src.geometry._tip_orientation import radial_tip_orientation
from toytree.drawing.src.geometry.root_stem import edge_midpoints
from toytree.layout.src.layout_circular import _parse_circular_layout
from toytree.utils import ToytreeError


# Note: see toytree/drawing/src/render_tree.py for rendering code.
def _is_full_circle_layout(layout: str) -> bool:
    """Return ``True`` if a circular layout spans 360 degrees."""
    try:
        return _parse_circular_layout(layout)[3]
    except ToytreeError:
        return False


class ToyTreeMark(Mark):
    """Tree Mark optionally including Node markers and tip labels."""

    def __init__(self, **kwargs):
        Mark.__init__(self, annotation=False)

        # relevant for Mark domain and extents
        self._coordinate_axes = ["x", "y"]
        """: names of the Cartesian axes."""
        self.ntable: np.ndarray = kwargs.get("ntable")
        """: coordinates of the Nodes."""
        self.etable: np.ndarray = kwargs.get("etable")
        """: 2D array of edge idx labels."""
        self.ttable: np.ndarray = kwargs.get("ttable")
        """: coordinates of tip Nodes (diff when tip_labels_align=True)"""

        # all validated style values
        for key, val in kwargs.items():
            setattr(self, key, val)

        if getattr(self, "edge_mask", None) is not None:
            self.edge_mask = self.edge_mask.copy()
            if getattr(self, "stem_coords", None) is None:
                self.edge_mask[-1] = False

        self._cached_domain: dict[str, tuple[float, float]] = {}
        self._cached_extents_xy: tuple[np.ndarray, ...] | None = None
        self._cached_coords_xy: tuple[np.ndarray, np.ndarray] | None = None

    @property
    def nnodes(self) -> int:
        """The number of nodes in the tree."""
        return self.ntable.shape[0]

    def get_edge_label_data(self):
        """Return selected midpoint coordinates and text in child-index order."""
        labels = getattr(self, "edge_labels", None)
        if labels is None or labels is False:
            return np.empty((0, 2)), np.empty(0, dtype=str)
        indices = np.flatnonzero(self.edge_mask)
        return edge_midpoints(self)[indices], self.edge_labels[indices]

    def get_edge_label_style(self):
        """Return the shared text style used for rendering and measuring."""
        return toyplot.style.combine(
            {"-toyplot-vertical-align": "middle"}, self.edge_labels_style
        )

    def _stem_fit_points(self):
        """Return extra path vertices for stems and their circular basal arcs."""
        if getattr(self, "stem_coords", None) is None:
            return np.empty((0, 2))
        if self.layout.startswith("c"):
            cached = getattr(self, "_cached_stem_fit_points", None)
            if cached is None:
                from toytree.drawing.src.geometry.path_edges import (
                    get_tree_edge_polylines,
                )

                x, y, _ = get_tree_edge_polylines(None, self, space="data", arc_steps=3)
                cached = np.column_stack([np.concatenate(x), np.concatenate(y)])
                self._cached_stem_fit_points = cached
            return cached
        return self.stem_coords

    def domain(self, axis: str) -> Tuple[float, float]:
        """Return node-coordinate domain for one Cartesian axis.

        For full-circle layouts (e.g., ``c`` or ``c0-360``) this returns a
        symmetric square domain so x/y scales remain identical. For fan
        layouts (e.g., ``c0-180``), axis domains use true x/y minimax values
        to avoid allocating empty space.
        """
        cached = self._cached_domain.get(axis)
        if cached is not None:
            return cached

        points = np.vstack([self.ntable, self._stem_fit_points()])
        if self.layout[0] == "c" and _is_full_circle_layout(self.layout):
            center = np.asarray(getattr(self, "layout_center", [0.0, 0.0]))
            domain = toyplot.data.minimax(points - center)
            absdomain = max(abs(i) for i in domain)
            offset = center[self._coordinate_axes.index(axis)]
            cached = (offset - absdomain, offset + absdomain)
        else:
            index = self._coordinate_axes.index(axis)
            domain = toyplot.data.minimax(points[:, index])
            cached = (float(domain[0]), float(domain[1]))
        self._cached_domain[axis] = cached
        return cached

    def _get_cached_coords_xy(self) -> tuple[np.ndarray, np.ndarray]:
        """Return immutable cached coordinates used by extent calculations."""
        if self._cached_coords_xy is None:
            coords = self.ntable.copy()
            coords[: self.ttable.shape[0], :] = self.ttable
            self._cached_coords_xy = (coords[:, 0], coords[:, 1])
        return self._cached_coords_xy

    def _get_cached_extents_xy(self) -> tuple[np.ndarray, ...]:
        """Return immutable cached extents for repeated finalize passes."""
        if self._cached_extents_xy is None:
            extents = [np.zeros(self.nnodes, dtype=float) for _ in range(4)]
            extents = set_node_label_extents(self, extents)
            extents = set_marker_extents(self, extents)
            extents = set_edge_extents(self, extents)
            extents = set_tip_label_extents(self, extents)
            self._cached_extents_xy = tuple(
                np.asarray(arr, dtype=float).copy() for arr in extents
            )
        return self._cached_extents_xy

    def extents(
        self, axis: Union[str, Sequence[str]]
    ) -> Tuple[Tuple[np.ndarray, ...], Tuple[np.ndarray, ...]]:
        """Return extents defined by tip labels and Node markers.

        This is extra padding to ensure node markers, e.g., circle doesn't
        get cut off by the axes. But most importantly it is to create
        padding to fit the tip labels. To do so requires parsing info
        about the tip labels style dict.

        Note
        ----
        Extents are [min-x, max-x, min-y, max-y]; remember that larger
        y-values are down on the canvas.

        Returns
        -------
        coords: tuple[np.ndarray, ...]
            Coordinate arrays in the order requested by ``axis``.
        extents: Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]
            Left, right, top, and bottom extent arrays. Each ndarray is
            length ``nnodes`` plus optional path vertices and selected edge labels.
        """
        axes = (
            [axis]
            if isinstance(axis, str) and axis in self._coordinate_axes
            else list(axis)
        )
        coords_xy = self._get_cached_coords_xy()
        extents_xy = self._get_cached_extents_xy()

        # Renderers may adjust returned arrays in-place, so preserve the cache
        # and hand out fresh copies on every call.
        coords = tuple(coords_xy[self._coordinate_axes.index(ax)].copy() for ax in axes)
        extents = tuple(arr.copy() for arr in extents_xy)
        extra = self._stem_fit_points()
        if len(extra):
            widths = getattr(self, "edge_widths", None)
            width = (
                float(np.max(widths))
                if widths is not None
                else float(self.edge_style.get("stroke-width", 2))
            )
            coords = tuple(
                np.concatenate([c, extra[:, self._coordinate_axes.index(ax)]])
                for c, ax in zip(coords, axes)
            )
            extents = tuple(
                np.concatenate(
                    [e, np.full(len(extra), (-1 if i in (0, 2) else 1) * width / 2)]
                )
                for i, e in enumerate(extents)
            )
        label_coords, labels = self.get_edge_label_data()
        if len(labels):
            label_extents = toyplot.text.extents(
                text=labels, angle=0, style=self.get_edge_label_style()
            )
            coords = tuple(
                np.concatenate([c, label_coords[:, self._coordinate_axes.index(ax)]])
                for c, ax in zip(coords, axes)
            )
            extents = tuple(
                np.concatenate([e, extra]) for e, extra in zip(extents, label_extents)
            )
        return coords, extents

    def get_companion_scale_spec(
        self,
        axes,
        *,
        axis: str = "auto",
        padding: float = 15.0,
        domain_override: tuple[float, float] | None = None,
    ):
        """Return companion scale metadata for rendering a tree ruler."""
        from toytree.drawing.src.axes.scale_axes import CompanionScaleSpec
        from toytree.drawing.src.axes.scale_bar import (
            _get_tree_scale_bounds_finalized,
            _resolve_circular_tree_locator_domain,
            _resolve_internal_tree_scale_domain,
            _resolve_tree_scale_axis,
            _validate_scale_padding,
        )

        resolved_axis = _resolve_tree_scale_axis(self, axis)
        resolved_padding = _validate_scale_padding(padding, "tree")
        tmin, tmax = _resolve_internal_tree_scale_domain(
            self,
            resolved_axis,
            domain_override,
        )
        shift = self.xbaseline if resolved_axis == "x" else self.ybaseline
        locator_min = float(tmin)
        locator_max = float(tmax)
        locator_sign = 1.0
        axis_domain = None
        if self.layout.startswith("c"):
            axis_domain = (float(tmin + shift), float(tmax + shift))
            if domain_override is None:
                (locator_min, locator_max), locator_sign = (
                    _resolve_circular_tree_locator_domain(float(tmin), float(tmax))
                )
        # Linear tree rulers use the rendered tree-depth span directly.
        # Circular rulers choose one visible half-domain, trim their spine
        # to that projected segment, and keep public tick values outward
        # from zero even when the selected segment lies on the negative side.
        return CompanionScaleSpec(
            key="tree",
            axis=resolved_axis,
            data_domain=(float(tmin), float(tmax)),
            locator_domain=(float(locator_min), float(locator_max)),
            bounds_getter=lambda: _get_tree_scale_bounds_finalized(
                axes,
                self,
                resolved_axis,
                resolved_padding,
                axis_domain=axis_domain,
            ),
            label_midpoint=0.5 * float(tmin + tmax),
            locator_sign=float(locator_sign),
            shift=float(shift),
            use_tree_domain_mark=True,
            axis_domain=axis_domain,
        )


def set_node_label_extents(mark: Mark, extents: List[np.ndarray]) -> List[np.ndarray]:
    """Return extents of node label text string extents."""
    # return if no labels
    if mark.node_labels is None:
        return extents

    # else return the calculated text extents
    ext = toyplot.text.extents(
        text=mark.node_labels, angle=0, style=mark.node_labels_style
    )
    extents[0] = np.min([extents[0], ext[0]], axis=0)
    extents[1] = np.max([extents[1], ext[1]], axis=0)
    extents[2] = np.min([extents[2], ext[2]], axis=0)
    extents[3] = np.max([extents[3], ext[3]], axis=0)
    return extents


def set_marker_extents(mark: Mark, extents: List[np.ndarray]) -> List[np.ndarray]:
    """Return extents of node label text string extents."""
    # return if no nodes
    if not any(mark.node_sizes):
        return extents

    # markers are symmetrical NxN unless 'rNxM'
    yext = np.zeros(mark.nnodes)
    xext = np.zeros(mark.nnodes)

    iter_data = zip(mark.node_markers, mark.node_sizes)
    for idx, (marker, size) in enumerate(iter_data):
        if marker.startswith("r"):
            width, height = [float(i) for i in marker[1:].split("x")]
        else:
            width, height = 1, 1
        yext[idx] = height * size
        xext[idx] = width * size

    # extent is half the markers dimension in either direction
    xext = xext / 2.0 + mark.node_style["stroke-width"]
    yext = yext / 2.0 + mark.node_style["stroke-width"]

    # set extents
    extents[0] = np.min([extents[0], -xext], axis=0)
    extents[1] = np.max([extents[1], xext], axis=0)
    extents[2] = np.min([extents[2], -yext], axis=0)
    extents[3] = np.max([extents[3], yext], axis=0)
    return extents


def set_edge_extents(mark: Mark, extents: List[np.ndarray]) -> List[np.ndarray]:
    """Return extents of edge stroke widths (usually small)."""
    if mark.edge_widths is None:
        widths = np.repeat(mark.edge_style["stroke-width"] / 2.0, mark.nnodes)
    else:
        widths = mark.edge_widths / 2.0

    extents[0] = np.min([extents[0], -widths], axis=0)
    extents[1] = np.max([extents[1], widths], axis=0)
    extents[2] = np.min([extents[2], -widths], axis=0)
    extents[3] = np.max([extents[3], widths], axis=0)
    return extents


def set_tip_label_extents(mark: Mark, extents: List[np.ndarray]) -> List[np.ndarray]:
    """Return extents for each tip label text string.

    Project the actual label angles and anchor shifts into each Cartesian
    direction. Circular and unrooted labels retain their per-tip orientation.
    """
    # return if not tip labels
    if mark.tip_labels is None:
        return extents

    # add layout-based angles and styles.
    angles = mark.tip_labels_angles
    tip_style = mark.tip_labels_style
    if mark.layout in ["u", "l"]:
        tip_style = mark.tip_labels_style.copy()
        offset = toyplot.units.convert(
            tip_style["-toyplot-anchor-shift"],
            "px",
            "px",
        )
        tip_style["text-anchor"] = "end"
        tip_style["-toyplot-anchor-shift"] = -offset

    # only concerned with tip Nodes
    ntips = len(mark.tip_labels)

    # Use the same radial orientation and anchors as the renderer.
    is_unrooted = mark.layout not in ["r", "l", "u", "d"]
    if is_unrooted:
        left = np.zeros(ntips)
        right = np.zeros(ntips)
        top = np.zeros(ntips)
        bottom = np.zeros(ntips)
        for idx, tip in enumerate(mark.tip_labels):
            angle, flip = radial_tip_orientation(mark.tip_labels_angles[idx])
            style = mark.tip_labels_style.copy()
            offset = toyplot.units.convert(
                style["-toyplot-anchor-shift"],
                "px",
                "px",
            )
            if flip:
                style["text-anchor"] = "end"
                style["-toyplot-anchor-shift"] = -offset
            ext = toyplot.text.extents(
                text=[tip],
                angle=[angle],
                style=style,
            )
            left[idx] = ext[0][0]
            right[idx] = ext[1][0]
            top[idx] = ext[2][0]
            bottom[idx] = ext[3][0]

        extents[0][:ntips] = np.min([extents[0][:ntips], left], axis=0)
        extents[1][:ntips] = np.max([extents[1][:ntips], right], axis=0)
        extents[2][:ntips] = np.min([extents[2][:ntips], top], axis=0)
        extents[3][:ntips] = np.max([extents[3][:ntips], bottom], axis=0)
        return extents

    # else return the calculated text extents
    ext = toyplot.text.extents(text=mark.tip_labels, angle=angles, style=tip_style)

    # only allow increasing extents
    extents[0][:ntips] = np.min([extents[0][:ntips], ext[0]], axis=0)
    extents[1][:ntips] = np.max([extents[1][:ntips], ext[1]], axis=0)
    extents[2][:ntips] = np.min([extents[2][:ntips], ext[2]], axis=0)
    extents[3][:ntips] = np.max([extents[3][:ntips], ext[3]], axis=0)
    return extents
