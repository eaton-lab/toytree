"""Local NNI backend selection and common checked transition construction."""


import numpy as np

from toytree.infer.src._shared._sequence_search_config import setting
from toytree.utils import ToytreeError


def resolve_backend(backend=None):
    """Select explicitly; never import Numba in the default NumPy path."""
    name = (
        setting("nni_backend") if backend is None else backend
    )
    if name == "numpy":
        return name, None
    if name != "numba":
        raise ToytreeError("TOYTREE_NNI_BACKEND must be 'numpy' or 'numba'.")
    try:
        from toytree.infer.src.search._sequence_nni_numba import local
    except ImportError as exc:
        raise ToytreeError(
            "The numba NNI backend requires the optional toytree[acceleration] extra."
        ) from exc
    return name, local


def transitions(model, lengths, rates):
    """Batch all five lengths/categories with the reference precision checks."""
    with np.errstate(over="ignore", invalid="ignore"):
        distances = np.asarray(lengths)[:, None] * np.asarray(rates)[None, :]
    if not np.isfinite(distances).all() or (distances < 0).any():
        raise ToytreeError("Rate-scaled lengths must be finite and nonnegative.")
    arguments = distances[..., None] * model._eigenvalues
    decay = np.exp(arguments)
    short = distances * abs(model._eigenvalues[0]) <= 0.1
    decay[short] = np.expm1(arguments[short])
    vectors = model._eigenvectors
    matrices = (vectors * decay[..., None, :]) @ vectors.T
    matrices *= np.sqrt(model._pi[None, :] / model._pi[:, None])
    matrices[short] += np.eye(4)
    matrices[distances == 0] = np.eye(4)
    if (
        not np.isfinite(matrices).all()
        or matrices.min(initial=0) < -1e-10
        or not np.allclose(matrices.sum(axis=-1), 1, atol=1e-10)
    ):
        raise ToytreeError("Transition probabilities lost numerical precision.")
    np.maximum(matrices, 0, out=matrices)
    matrices /= matrices.sum(axis=-1)[..., None]
    return matrices


def compiled_transitions(model, lengths, rates):
    """Translate compiled precision failures into the existing clear errors."""
    from toytree.infer.src.likelihood._sequence_transition_numba import (
        checked_transitions,
    )

    matrices, status = checked_transitions(
        np.asarray(lengths),
        np.asarray(rates),
        model._eigenvalues,
        model._eigenvectors,
        model._pi,
    )
    if status == 1:
        raise ToytreeError("Rate-scaled lengths must be finite and nonnegative.")
    if status == 2:
        raise ToytreeError("Transition probabilities lost numerical precision.")
    return matrices


def resolve_strategy(backend):
    """Select fully checked fitting unless heuristic screening is requested."""
    strategy = setting("nni_strategy")
    if strategy not in ("checked", "screen"):
        raise ToytreeError("TOYTREE_NNI_STRATEGY must be 'checked' or 'screen'.")
    if strategy == "screen" and backend != "numba":
        raise ToytreeError("The screen strategy requires TOYTREE_NNI_BACKEND=numba.")
    return strategy
