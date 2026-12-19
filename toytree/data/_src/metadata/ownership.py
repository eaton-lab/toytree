"""Set-compatible access to ownership stored in the feature schema."""

from collections.abc import MutableSet

from toytree.utils import ToytreeError

EDGE_DEFAULTS = frozenset({"dist", "support"})
NODE_ONLY = frozenset({"name", "idx", "height", "up", "children"})


def canonical_feature(name):
    if not isinstance(name, str) or not name:
        raise ToytreeError("Feature names must be nonempty strings.")
    return "dist" if name == "_dist" else name


def validate_association(feature, association):
    feature = canonical_feature(feature)
    if association not in ("node", "edge"):
        raise ToytreeError("association must be 'node' or 'edge'.")
    if feature in EDGE_DEFAULTS and association != "edge":
        raise ToytreeError(f"{feature} is always associated with edges.")
    if (feature in NODE_ONLY or feature.startswith("_")) and association == "edge":
        raise ToytreeError(f"{feature} cannot be associated with edges.")
    return feature


class EdgeFeatureView(MutableSet):
    """A live ownership view; nonmutating set operations return plain sets.

    Mutations are atomic. Mandatory dist/support membership cannot be removed;
    clear, assignment, and intersection only change custom feature ownership.
    """

    def __init__(self, tree):
        self._tree = tree

    def __iter__(self):
        return iter(
            EDGE_DEFAULTS
            | {
                key
                for key, value in self._tree._feature_metadata.items()
                if value.get("association") == "edge"
            }
        )

    def __len__(self):
        return sum(1 for _ in self)

    def __contains__(self, key):
        return (
            key in EDGE_DEFAULTS
            or self._tree._feature_metadata.get(key, {}).get("association") == "edge"
        )

    @classmethod
    def _from_iterable(cls, values):
        return set(values)

    def __repr__(self):
        return repr(set(self))

    def copy(self):
        return set(self)

    def union(self, *others):
        """Return a plain union set without changing ownership."""
        return set(self).union(*others)

    def intersection(self, *others):
        """Return a plain intersection set."""
        return set(self).intersection(*others)

    def difference(self, *others):
        """Return a plain difference set."""
        return set(self).difference(*others)

    def symmetric_difference(self, other):
        """Return a plain symmetric difference set."""
        return set(self).symmetric_difference(other)

    def issubset(self, other):
        """Test membership against any iterable."""
        return set(self).issubset(other)

    def issuperset(self, other):
        """Test membership against any iterable."""
        return set(self).issuperset(other)

    def replace(self, values):
        if isinstance(values, (str, bytes)):
            raise ToytreeError("edge_features must be a collection of feature names.")
        names = {validate_association(name, "edge") for name in values} | EDGE_DEFAULTS
        metadata = {
            key: dict(value) for key, value in self._tree._feature_metadata.items()
        }
        for key in set(self) - names:
            metadata[key].pop("association", None)
            if not metadata[key]:
                del metadata[key]
        for key in names - EDGE_DEFAULTS:
            metadata.setdefault(key, {})["association"] = "edge"
        self._tree._feature_metadata = metadata

    def add(self, value):
        self.replace(set(self) | {value})

    def discard(self, value):
        self.replace(set(self) - {value})

    def clear(self):
        self.replace(())

    def update(self, *values):
        self.replace(set(self).union(*values))

    def difference_update(self, *values):
        self.replace(set(self).difference(*values))

    def intersection_update(self, *values):
        self.replace(set(self).intersection(*values))

    def symmetric_difference_update(self, values):
        self.replace(set(self).symmetric_difference(values))

    def pop(self):
        custom = set(self) - EDGE_DEFAULTS
        if not custom:
            raise KeyError("No removable edge features.")
        value = custom.pop()
        self.discard(value)
        return value

    def __ior__(self, other):
        self.update(other)
        return self

    def __iand__(self, other):
        self.intersection_update(other)
        return self

    def __isub__(self, other):
        self.difference_update(other)
        return self

    def __ixor__(self, other):
        self.symmetric_difference_update(other)
        return self
