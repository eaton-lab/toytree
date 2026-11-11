"""Scoped accelerator configuration without process-wide environment mutation.

A search owns an immutable snapshot. Nested fitting calls inherit that snapshot
through a context-local scope, which is restored even when fitting fails. Legacy
callers outside a scope retain their existing environment-selected behavior.
Public fast search selects an explicit accelerator configuration here.
"""

import os
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import asdict, dataclass

from toytree.utils import ToytreeError

_OPTIONS = {
    "pruning_backend": ("TOYTREE_PRUNING_BACKEND", "numpy", ("numpy", "numba")),
    "nni_backend": ("TOYTREE_NNI_BACKEND", "numpy", ("numpy", "numba")),
    "branch_backend": ("TOYTREE_BRANCH_BACKEND", "scipy", ("scipy", "coordinate")),
    "nni_strategy": ("TOYTREE_NNI_STRATEGY", "checked", ("checked", "screen")),
    "nni_batching": ("TOYTREE_NNI_BATCHING", "off", ("off", "compatible")),
    "joint_starts": ("TOYTREE_JOINT_STARTS", "all", ("all", "first_verified")),
}
_ACTIVE = ContextVar("toytree_sequence_search_configuration", default=None)


@dataclass(frozen=True)
class SearchConfig:
    """Private, validated policy snapshot; does not import optional compilers."""

    pruning_backend: str = "numpy"
    nni_backend: str = "numpy"
    branch_backend: str = "scipy"
    nni_strategy: str = "checked"
    nni_batching: str = "off"
    joint_starts: str = "all"

    def __post_init__(self):
        for field, (variable, _, allowed) in _OPTIONS.items():
            if getattr(self, field) not in allowed:
                raise ToytreeError(f"{variable} must be one of {allowed}.")
        if self.nni_strategy == "screen" and self.nni_backend != "numba":
            raise ToytreeError("The screen strategy requires the numba NNI backend.")

    @classmethod
    def current(cls):
        """Snapshot the active policy or the legacy environment selections."""
        active = _ACTIVE.get()
        if active is not None:
            return active
        return cls(
            **{
                field: os.environ.get(variable, default)
                for field, (variable, default, _) in _OPTIONS.items()
            }
        )

    def to_dict(self):
        """Return independent metadata suitable for a result or validation record."""
        return asdict(self)


def setting(field):
    """Resolve one choice, preserving lazy legacy validation outside a scope."""
    active = _ACTIVE.get()
    if active is not None:
        return getattr(active, field)
    variable, default, _ = _OPTIONS[field]
    return os.environ.get(variable, default)


@contextmanager
def search_configuration(config):
    """Temporarily bind an explicit policy in this execution context only."""
    if not isinstance(config, SearchConfig):
        raise TypeError("config must be a SearchConfig")
    token = _ACTIVE.set(config)
    try:
        yield config
    finally:
        _ACTIVE.reset(token)


def configured_search(function):
    """Route explicit fast searches without changing legacy standard calls."""
    import warnings
    from functools import wraps

    @wraps(function)
    def wrapped(*args, **kwargs):
        mode = kwargs.get("search_mode", "standard")
        if mode not in ("standard", "fast"):
            raise ToytreeError("search_mode must be 'standard' or 'fast'.")
        if mode == "standard":
            return function(*args, **kwargs)
        reason = None
        if kwargs.get("verify_neighbors") or kwargs.get("verify_joint_neighbors"):
            reason = "Explicit neighborhood audits currently use standard search."
        else:
            try:
                from toytree.infer.src.search import _sequence_fast_search  # noqa: F401
            except ImportError:
                reason = (
                    "Fast search requires the optional toytree[acceleration] extra."
                )
        config = (
            SearchConfig()
            if reason
            else SearchConfig(
                pruning_backend="numba",
                nni_backend="numba",
                branch_backend="coordinate",
                nni_strategy="screen",
                nni_batching="compatible",
                joint_starts="first_verified",
            )
        )
        if reason:
            kwargs = {**kwargs, "search_mode": "standard"}
            warnings.warn(
                reason + " Falling back to standard search.",
                RuntimeWarning,
                stacklevel=2,
            )
        with search_configuration(config):
            result = function(*args, **kwargs)
        if kwargs.get("full", False):
            result["search_configuration"] = dict(
                requested_mode="fast",
                effective_mode="standard" if reason else "fast",
                fallback_reason=reason,
                **config.to_dict(),
            )
        return result

    return wrapped
