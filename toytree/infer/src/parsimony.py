"""Compatibility imports for trait parsimony, now implemented in PCM."""

import warnings
from functools import wraps

from toytree.pcm.src.parsimony.parsimony import (
    consistency_and_retention_indices as _pcm_indices,
)
from toytree.pcm.src.parsimony.parsimony import (
    convert_trait_to_idx_dict as convert_trait_to_idx_dict,
)
from toytree.pcm.src.parsimony.parsimony import (
    fitch_parsimony_score as fitch_parsimony_score,
)

__all__ = ["consistency_and_retention_indices"]


@wraps(_pcm_indices)
def consistency_and_retention_indices(*args, **kwargs):
    """Forward the deprecated infer entry point to the PCM implementation."""
    warnings.warn(
        "toytree.infer.consistency_and_retention_indices is deprecated; "
        "use toytree.pcm.consistency_and_retention_indices instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    return _pcm_indices(*args, **kwargs)
