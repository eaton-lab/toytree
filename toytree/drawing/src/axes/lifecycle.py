"""Invalidate and settle Toyplot axes after drawing geometry changes.

This module owns the dependency on Toyplot's private fit-cache operations.
Companion axes share the host geometry token, not mutable fit state.
"""

from toyplot.coordinates import (
    Cartesian,
    _cartesian_max_extent_overflow_px,
    _cartesian_projected_domain_tuple,
    _cartesian_reset_expand_cache,
)

from .scale_axes import get_toytree_scale_cartesian

TOYTREE_CARTESIAN_FIT_PX_TOL = 0.5
TOYTREE_CARTESIAN_FIT_EXTRA_ITER = 10


def invalidate_cartesian_fit_cache(axes: Cartesian) -> None:
    """Invalidate Toyplot Cartesian fit / extent caches after adding marks.

    Toyplot's ``Cartesian.add_mark()`` links the mark into the scenegraph
    but does not clear previously cached finalize state. If a canvas has
    already been rendered, autosize / clipping can remain stale unless
    these caches are reset before the next render.
    """
    axes._finalized = None
    axes._expand_domain_range_x = None
    axes._expand_domain_range_y = None
    axes._expand_domain_range_left = None
    axes._expand_domain_range_right = None
    axes._expand_domain_range_top = None
    axes._expand_domain_range_bottom = None
    increment_cartesian_geometry_token(axes)

    # Keep every registered companion axes dirty so projections stay
    # synchronized after host extents change.
    tree_registry = getattr(axes, "_toytree_tree_scale_axes", None) or {}
    mark_registry = getattr(axes, "_toytree_mark_scale_axes", None) or {}
    companions = list(tree_registry.values()) + list(mark_registry.values())
    if not companions:
        scale_axes = get_toytree_scale_cartesian(axes, create=False)
        companions = [] if scale_axes is None else [scale_axes]

    for scale_axes in companions:
        scale_axes._finalized = None
        scale_axes._expand_domain_range_x = None
        scale_axes._expand_domain_range_y = None
        scale_axes._expand_domain_range_left = None
        scale_axes._expand_domain_range_right = None
        scale_axes._expand_domain_range_top = None
        scale_axes._expand_domain_range_bottom = None


def increment_cartesian_geometry_token(axes: Cartesian) -> int:
    """Advance the host-geometry token and clear geometry-derived caches."""
    token = int(getattr(axes, "_toytree_host_geometry_token", 0)) + 1
    axes._toytree_host_geometry_token = token
    axes._toytree_projected_tip_slot_cache = None
    return token


def stabilize_cartesian_fit(
    axes: Cartesian,
    extra_iterations: int = TOYTREE_CARTESIAN_FIT_EXTRA_ITER,
) -> None:
    """Finalize one Cartesian and lightly extend autosize if needed.

    Toyplot's finalize pass is usually sufficient on its own, but large
    pixel-offset annotations can still leave a small amount of residual
    overflow. This helper allows a few extra projected-domain passes to
    settle those cases without chasing subpixel-perfect convergence.
    """
    axes._finalize()
    overflow = _cartesian_max_extent_overflow_px(axes)
    if overflow <= TOYTREE_CARTESIAN_FIT_PX_TOL:
        return

    extra_iterations = int(extra_iterations)
    xaxis = axes.x
    yaxis = axes.y
    previous_domain = _cartesian_projected_domain_tuple(axes)

    # Reuse Toyplot's own iterative expansion logic, but allow a few
    # extra rounds and a tighter tolerance for large annotation offsets.
    for idx in range(extra_iterations):
        _cartesian_reset_expand_cache(axes)
        # Restart each pass from the last projected display-domain so Toyplot
        # expands from the current stable viewport instead of the raw domain.
        xaxis._display_min, xaxis._display_max = (
            previous_domain[0],
            previous_domain[1],
        )
        yaxis._display_min, yaxis._display_max = (
            previous_domain[2],
            previous_domain[3],
        )
        axes._finalized = None
        axes._finalize_once()
        current_domain = _cartesian_projected_domain_tuple(axes)
        overflow = _cartesian_max_extent_overflow_px(axes)
        previous_domain = current_domain
        if overflow <= TOYTREE_CARTESIAN_FIT_PX_TOL:
            break
        if idx < (extra_iterations - 1):
            axes._finalized = None

    # Write the settled projected domain back once more so later host
    # projections and companion syncing use the same finalized viewport.
    xaxis._display_min, xaxis._display_max = previous_domain[0], previous_domain[1]
    yaxis._display_min, yaxis._display_max = previous_domain[2], previous_domain[3]
    axes._finalized = None
    axes._finalize_once()


def finalize_cartesian_with_tip_bar_domains(axes: Cartesian) -> None:
    """Finalize host axes and extend Toyplot fitting only if needed."""
    axes._finalize()
    if _cartesian_max_extent_overflow_px(axes) > TOYTREE_CARTESIAN_FIT_PX_TOL:
        stabilize_cartesian_fit(axes)
