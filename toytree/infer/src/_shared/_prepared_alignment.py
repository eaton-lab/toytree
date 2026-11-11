"""Private encoded observations reused across ordered bootstrap draws."""

import numpy as np


class PreparedAlignment:
    """Reuse observation arrays with per-instance mutable encoding/pattern caches."""

    def __init__(self, codes, labels, templates=None):
        self.codes = codes
        self.labels = labels
        self.templates = {} if templates is None else templates
        self.missing_codes = None
        self.masks = {}
        self.pruning_patterns = {}
        self.pruning_orders = {}

    def encoded(self, ambiguity):
        """Return the requested observation policy without validating characters."""
        if ambiguity == "fractional":
            return self.codes
        if self.missing_codes is None:
            if np.any(self.codes >= 4):
                self.missing_codes = self.codes.copy()
                self.missing_codes[self.missing_codes >= 4] = -1
            else:
                self.missing_codes = self.codes
        return self.missing_codes

    def complete_mask(self, ambiguity):
        """Cache columns usable in every row for an observation policy."""
        if ambiguity not in self.masks:
            self.masks[ambiguity] = np.all(self.encoded(ambiguity) >= 0, axis=0)
        return self.masks[ambiguity]

    def select_sites(self, columns):
        """Gather the same ordered columns as the public alignment selection."""
        columns = np.asarray(columns) if not isinstance(columns, slice) else columns
        if (
            isinstance(columns, np.ndarray)
            and columns.dtype == bool
            and columns.ndim == 1
            and len(columns) == self.codes.shape[1]
            and columns.all()
        ):
            return self
        child = PreparedAlignment(self.codes[:, columns], self.labels, self.templates)
        if self.missing_codes is not None:
            child.missing_codes = (
                child.codes
                if self.missing_codes is self.codes
                else self.missing_codes[:, columns]
            )
        child.masks = {key: value[columns] for key, value in self.masks.items()}
        return child


def pruning_data(alignment, codes, labels, tip_names):
    """Reuse compressed observations while retaining np.unique's exact order.

    Cache only one reordered view per observation policy. Mutable likelihood
    buffers and topology are never shared. Resampled alignments own new caches.
    """
    order = tuple(labels.index(name) for name in tip_names)
    if not isinstance(alignment, PreparedAlignment):
        ordered = codes[list(order)]
        patterns, inverse, counts = np.unique(
            ordered.T, axis=0, return_inverse=True, return_counts=True
        )
        return patterns, inverse, counts, (ordered >= 0).sum(0), (ordered >= 0).sum(1)
    policy = "fractional" if codes is alignment.codes else "missing"
    if policy not in alignment.pruning_patterns:
        patterns, inverse, counts = np.unique(
            codes.T, axis=0, return_inverse=True, return_counts=True
        )
        alignment.pruning_patterns[policy] = (
            patterns,
            inverse,
            counts,
            (codes >= 0).sum(0),
            (codes >= 0).sum(1),
        )
    previous = alignment.pruning_orders.get(policy)
    if previous is not None and previous[0] == order:
        return previous[1]
    patterns, inverse, counts, observed, tips = alignment.pruning_patterns[policy]
    reordered = patterns[:, order]
    # np.unique sorts lexicographically with the first taxon as primary key.
    permutation = np.lexsort(reordered.T[::-1])
    remap = np.empty(len(permutation), dtype=np.intp)
    remap[permutation] = np.arange(len(permutation))
    result = (
        reordered[permutation],
        remap[inverse],
        counts[permutation],
        observed,
        tips[list(order)],
    )
    for value in result:
        value.setflags(write=False)
    alignment.pruning_orders[policy] = (order, result)
    return result
