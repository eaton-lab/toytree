"""Conservative compatible-move scheduling, independent of likelihood additivity."""

from toytree.infer.src._shared._sequence_search_config import setting
from toytree.utils import ToytreeError


def batching_enabled():
    """Select the experimental scheduler explicitly without changing defaults."""
    value = setting("nni_batching")
    if value not in ("off", "compatible"):
        raise ToytreeError("TOYTREE_NNI_BATCHING must be 'off' or 'compatible'.")
    return value == "compatible"


def compatible_proposals(proposals, *, shared_flanks=False):
    """Greedily select compatible neighborhoods in stable descending score order."""
    selected, touched, centers = [], set(), set()
    for item in sorted(proposals, key=lambda item: -item[0]):
        local = item[1]
        nodes = {local.u, local.v, *local.clades}
        central = {local.u, local.v}
        if not nodes & touched or (
            shared_flanks and not central & touched and not nodes & centers
        ):
            selected.append(item)
            touched.update(nodes)
            centers.update(central)
    return selected
