"""Feature metadata vocabulary and migration at persisted-state boundaries."""

from collections.abc import Mapping
from copy import deepcopy

from toytree.utils import ToytreeError

from .ownership import EDGE_DEFAULTS, canonical_feature, validate_association

# This is the supported vocabulary, not a list of scientifically certified tags.
METADATA_TAGS = {
    "association": {
        "values": ("node", "edge"),
        "consumers": ("rooting", "writer", "consensus"),
        "tests": "tests/core/test_metadata_ownership.py",
    },
    "state_labels": {
        "values": "ordered unique strings or integers",
        "consumers": ("value validation", "PCM", "categorical colors", "pie markers"),
        "tests": "tests/pcm/test_state_label_metadata.py",
    },
    "type": {
        "values": ("categorical", "probabilities"),
        "consumers": ("value validation", "PCM", "drawing"),
        "tests": "tests/core/test_feature_metadata.py",
    },
    "notes": {
        "values": "mapping with string keys",
        "consumers": (),
        "tests": "tests/core/test_metadata_ownership.py",
    },
}


def migrate_metadata(entry):
    """Move legacy descriptive keys into notes; only use on legacy state."""
    from .validation import validate_metadata

    if not isinstance(entry, Mapping):
        raise ToytreeError("Legacy feature metadata must be a mapping.")
    if "value_kind" in entry or "value-kind" in entry:
        raise ToytreeError("Obsolete metadata key: declare interpretation with 'type'.")
    result = deepcopy(dict(entry))
    extras = set(result) - set(METADATA_TAGS)
    if extras:
        notes = result.setdefault("notes", {})
        if not isinstance(notes, Mapping):
            raise ToytreeError("notes must be a mapping.")
        notes = result["notes"] = dict(notes)
        for key in extras:
            if key in notes:
                raise ToytreeError(f"Conflicting legacy notes entry: {key}")
            notes[key] = result.pop(key)
    return validate_metadata(result)


def resolve_metadata(tree, feature, entered, edge=False, *, mode="replace", values=()):
    """Resolve an editing declaration; persisted metadata stays strictly validated.

    Update mode merges explicit fields and note keys. Categorical inference is
    confined to this editing boundary and uses the complete resulting feature.
    """
    from .validation import validate_metadata

    feature = canonical_feature(feature)
    old = tree._feature_metadata.get(feature, {})
    if mode not in {"replace", "update"}:
        raise ToytreeError("metadata_mode must be 'replace' or 'update'.")
    if entered is not None and not isinstance(entered, Mapping):
        raise ToytreeError("metadata must be a mapping with string keys.")
    result = deepcopy(dict(old if entered is None else entered))
    if entered is not None and mode == "update":
        result = {**deepcopy(old), **result}
        if "notes" in entered:
            if not isinstance(entered["notes"], Mapping):
                raise ToytreeError("notes must be a mapping.")
            result["notes"] = {**deepcopy(old.get("notes", {})), **entered["notes"]}
    if result.get("type") == "categorical" and "state_labels" not in result:
        from .validation import is_missing_scalar, validate_state_labels

        if "state_labels" in old:
            result["state_labels"] = old["state_labels"]
        else:
            observed = [v for v in values if not is_missing_scalar(v)]
            # Validate the value types before deduplicating (bool == int, and
            # unhashable containers must not slip into inferred declarations).
            from numbers import Integral

            if not observed or not (
                all(isinstance(v, str) for v in observed)
                or all(
                    isinstance(v, Integral) and not isinstance(v, bool)
                    for v in observed
                )
            ):
                raise ToytreeError(
                    "Cannot infer categorical states: provide nonmissing strings "
                    "or integers, or supply --state-labels / state_labels explicitly."
                )
            result["state_labels"] = validate_state_labels(sorted(set(observed)))
    result = validate_metadata(result)
    if "association" not in result and "association" in old:
        result["association"] = old["association"]
    if edge:
        if (
            result.get("association") == "node"
            and entered is not None
            and "association" in entered
        ):
            raise ToytreeError("edge=True conflicts with association='node'.")
        result["association"] = "edge"
    if "association" in result:
        validate_association(feature, result["association"])
    return result


def restore_metadata(tree, metadata, *, legacy=False, edge_features=()):
    """Validate a complete schema and values before replacing tree metadata."""
    from .validation import validate_feature_values, validate_metadata

    if not isinstance(metadata, Mapping):
        raise ToytreeError("feature_metadata must be a mapping.")
    result = {}
    for key, entry in metadata.items():
        key = canonical_feature(key)
        if key in result:
            raise ToytreeError(f"Duplicate canonical feature metadata: {key}")
        value = migrate_metadata(entry) if legacy else validate_metadata(entry)
        validate_association(
            key, value.get("association", "edge" if key in EDGE_DEFAULTS else "node")
        )
        if "state_labels" in value:
            validate_feature_values([getattr(n, key, None) for n in tree], value)
        if value:
            result[key] = value
    for key in edge_features:
        key = validate_association(key, "edge")
        if result.get(key, {}).get("association") == "node":
            raise ToytreeError(f"Conflicting legacy edge ownership for {key}.")
        if key not in EDGE_DEFAULTS:
            result.setdefault(key, {})["association"] = "edge"
    tree._feature_metadata = result
