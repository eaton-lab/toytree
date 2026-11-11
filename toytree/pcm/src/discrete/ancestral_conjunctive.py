"""Deterministic ancestral labels for clades with unanimous tip states."""

from numbers import Integral

import numpy as np
import pandas as pd

from toytree.core import ToyTree
from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.data._src.metadata import (
    is_missing_scalar,
    metadata_from_data,
    validate_state_labels,
)
from toytree.pcm.src._shared._inference_utils import align_series
from toytree.pcm.src._shared.validation import validate_bool
from toytree.utils import ToytreeError

__all__ = ["infer_ancestral_states_discrete_conjunctive"]


@add_subpackage_method(PhyloCompAPI)
def infer_ancestral_states_discrete_conjunctive(
    tree: ToyTree,
    data: str | pd.Series,
    inplace: bool = False,
    state_labels=None,
    unlabeled_state=None,
) -> dict:
    """Assign a state only to ancestors whose descendant tips all share it.

    This conjunctive rule propagates unanimous labels toward the root. Mixed
    states or any missing descendant observation leave an ancestor unassigned
    (None). A missing observation is never treated as a background state.
    This is deterministic clade labeling, not a fitted evolutionary model:
    it returns no likelihood, posterior probabilities, or uncertainty estimates.

    Parameters
    ----------
    tree : ToyTree
        Tree whose current top node defines the root. Root placement matters;
        branch lengths do not. Multifurcations and single-tip trees are supported.
    data : str or pandas.Series
        Tip states from a feature or a Series indexed by node indices, exact
        names, or Nodes. Use indices when names are duplicated. States must be
        homogeneous strings or integers, excluding bool. Integral floats from
        pandas missing-value coercion are accepted as integers. Missing or absent
        tips remain unassigned. Existing internal observations are ignored:
        every internal state is recalculated from its descendant tips.
    inplace : bool
        If True, also save the result as ``{trait}_anc`` on the input tree,
        replacing that feature and its metadata after validation. Otherwise
        leave the tree unchanged. The return type is the same in both modes.
    state_labels : sequence of str or int, optional
        State order, including unused states. Defaults to feature/Series metadata
        or pandas categories, then sorted observed tip states. Explicit labels
        must agree with the declared state set. An all-missing trait requires a
        declaration. Ordering has no effect on the labeling rule.
    unlabeled_state : str or int, optional
        Replace unassigned outputs, including missing tips, with this value.
        Defaults to None. The value must have the same string/integer type as
        the state labels; a new label is appended to the output state order.
        Replacement happens after reconstruction and never changes the rule.
        Choosing an existing state intentionally merges unassigned outputs with
        that state. The input observations and their metadata remain unchanged.

    Returns
    -------
    dict
        ``data`` is a DataFrame indexed by node index, with one object-dtype
        column ``{trait}_anc`` containing tip observations and ancestral labels.
        Its ``feature_metadata`` attribute declares categorical node states and
        preserves their order and integer/string type. An unnamed Series uses
        ``trait`` as its name. ``model_fit`` is None because no model is fitted.

    Notes
    -----
    Conjunctive labeling is used to group branches for HyPhy analyses; see
    section 2.2.2 of https://doi.org/10.3389/fmicb.2023.1309156. The rule does
    not establish that a homogeneous clade's ancestor actually had that state.
    Node labels can be used to label incoming branches; the root has no ordinary
    incoming branch. Choose the rooting and treatment of missing observations
    before constructing branch groups.

    Examples
    --------
    >>> import toytree
    >>> tree = toytree.tree("((a:1,b:1):1,c:2);")
    >>> tree = tree.set_node_data("X", {"a": "A", "b": "A", "c": "B"})
    >>> result = tree.pcm.infer_ancestral_states_discrete_conjunctive("X")
    >>> result["data"]["X_anc"].tolist()
    ['A', 'A', 'B', 'A', None]
    """
    if not isinstance(tree, ToyTree):
        raise ToytreeError("tree must be a ToyTree instance.")
    inplace = validate_bool(inplace, "inplace")
    if isinstance(data, str):
        if data not in tree.features:
            raise ToytreeError(f"Feature {data!r} is not present on the tree.")
        source = tree.get_node_data(data, dtype=object)
        trait = data
    elif isinstance(data, pd.Series):
        source = data
        trait = data.name if data.name is not None else "trait"
        if not isinstance(trait, str) or not trait.strip():
            raise ToytreeError("Series name must be a nonempty string or None.")
    else:
        raise ToytreeError("data must be a feature name (str) or pandas Series.")

    carried = metadata_from_data(source) or {}
    if carried.get("type") == "probabilities":
        raise ToytreeError(
            "Conjunctive labeling requires categorical states, not probabilities."
        )
    observations = align_series(tree, source).iloc[: tree.ntips]
    values = []
    for value in observations:
        if is_missing_scalar(value):
            values.append(None)
            continue
        if (
            isinstance(value, (float, np.floating))
            and np.isfinite(value)
            and value.is_integer()
        ):
            value = int(value)
        if isinstance(value, (bool, np.bool_)) or not isinstance(
            value, (str, Integral)
        ):
            raise ToytreeError(
                "Tip states must be strings or integers, "
                "not Boolean or compound values."
            )
        values.append(str(value) if isinstance(value, str) else int(value))
    observed = tuple(dict.fromkeys(value for value in values if value is not None))
    if observed:
        validate_state_labels(observed)
    declared = carried.get("state_labels")
    labels = (
        validate_state_labels(state_labels) if state_labels is not None else declared
    )
    if labels is None:
        if not observed:
            raise ToytreeError(
                "No observed tip states; declare state_labels for an all-missing trait."
            )
        labels = tuple(sorted(observed))
    if declared is not None and set(labels) != set(declared):
        raise ToytreeError(
            "state_labels conflict with the data's declared state labels."
        )
    if not set(observed).issubset(labels):
        raise ToytreeError("Observed tip states are absent from state_labels.")

    output_labels = tuple(labels)
    if unlabeled_state is not None:
        marker = validate_state_labels([unlabeled_state])[0]
        if isinstance(marker, str) != isinstance(labels[0], str):
            raise ToytreeError(
                "unlabeled_state must match the state labels' string/integer type."
            )
        if marker not in output_labels:
            output_labels += (marker,)
        unlabeled_state = marker

    # ToyTree indices place all children before their parent: one linear pass.
    values.extend([None] * (tree.nnodes - tree.ntips))
    for node in tree[tree.ntips :]:
        first = values[node.children[0].idx]
        if first is not None and all(
            values[child.idx] == first for child in node.children
        ):
            values[node.idx] = first
    name = f"{trait}_anc"
    metadata = dict(association="node", type="categorical", state_labels=output_labels)
    if unlabeled_state is not None:
        values = [unlabeled_state if value is None else value for value in values]
        metadata["notes"] = {"unlabeled_state": unlabeled_state}
    frame = pd.DataFrame({name: pd.Series(values, dtype=object)})
    frame.attrs["feature_metadata"] = {name: metadata}
    if inplace:
        tree.set_node_data(name, frame[name].to_dict(), metadata=metadata, inplace=True)
    return {"model_fit": None, "data": frame}
