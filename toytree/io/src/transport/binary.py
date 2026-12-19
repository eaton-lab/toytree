"""Versioned pickle transport for trusted local trees, not untrusted files."""

import pickle

from toytree.utils import ToytreeError

BINARY_TREE_MAGIC_V1 = b"TOYTREE_BIN_V1\n"
BINARY_TREE_MAGIC_V2 = b"TOYTREE_BIN_V2\n"
BINARY_TREE_MAGIC = b"TOYTREE_BIN_V3\n"


def is_binary_tree_payload(data):
    """Recognize supported native transport versions."""
    return data.startswith(
        (BINARY_TREE_MAGIC, BINARY_TREE_MAGIC_V2, BINARY_TREE_MAGIC_V1)
    )


def serialize_tree_binary(tree):
    """Store nodes and the full feature schema, including edge ownership."""
    # Validate a separate wrapper without copying the node graph.
    from toytree.core.tree import ToyTree
    from toytree.data._src.metadata import restore_metadata

    checked = object.__new__(ToyTree)
    checked.__dict__.update(tree.__dict__)
    restore_metadata(checked, tree.feature_metadata)
    return BINARY_TREE_MAGIC + pickle.dumps(
        {"root": tree.treenode, "feature_metadata": checked.feature_metadata},
        protocol=pickle.HIGHEST_PROTOCOL,
    )


def deserialize_tree_binary(data):
    """Read V1/V2/V3; old payloads cannot recover omitted edge ownership."""
    from toytree.core.node import Node
    from toytree.core.tree import ToyTree
    from toytree.data._src.metadata import restore_metadata

    headers = (BINARY_TREE_MAGIC, BINARY_TREE_MAGIC_V2, BINARY_TREE_MAGIC_V1)
    header = next((value for value in headers if data.startswith(value)), None)
    if header is None:
        raise ToytreeError("binary payload is not in toytree transport format.")
    raw = data[len(header) :]
    if not raw:
        raise ToytreeError("binary payload is empty.")
    try:
        payload = pickle.loads(raw)
    except Exception as exc:
        raise ToytreeError("could not decode binary tree payload.") from exc
    metadata = {}
    if header == BINARY_TREE_MAGIC_V1:
        node = payload
    else:
        if not isinstance(payload, dict) or not isinstance(
            payload.get("feature_metadata"), dict
        ):
            raise ToytreeError("binary payload must contain root and feature_metadata.")
        metadata = payload["feature_metadata"]
        node = payload.get("root")
    if not isinstance(node, Node):
        raise ToytreeError("binary payload does not contain a Node tree object.")
    tree = ToyTree(node)
    restore_metadata(tree, metadata, legacy=header != BINARY_TREE_MAGIC)
    return tree
