"""Validated feature schemas and ownership; heavy validators load on demand."""

from importlib import import_module

_VALIDATION = {
    "is_missing_scalar",
    "metadata_from_data",
    "validate_feature_values",
    "validate_metadata",
    "validate_state_labels",
}
_SCHEMA = {"METADATA_TAGS", "migrate_metadata", "resolve_metadata", "restore_metadata"}
__all__ = sorted(_VALIDATION | _SCHEMA)


def __getattr__(name):
    if name not in __all__:
        raise AttributeError(name)
    module = import_module(
        f"{__name__}.{'validation' if name in _VALIDATION else 'schema'}"
    )
    value = getattr(module, name)
    globals()[name] = value
    return value
