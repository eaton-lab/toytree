"""Versioned, strict JSON export for complete high-level inference results."""

import json
import math
import os
import tempfile
from collections.abc import Mapping
from pathlib import Path

import numpy as np
import pandas as pd

from toytree.core import ToyTree
from toytree.infer.src.models.nucleotide_model import NucleotideModel
from toytree.infer.src.models.site_rates import SiteRateMixture
from toytree.utils import ToytreeError


def validate_json_file(value):
    """Validate an optional output path before starting inference."""
    if value is None:
        return None
    if not isinstance(value, (str, Path)) or not str(value):
        raise ToytreeError("json_file must be None, a nonempty str, or a Path.")
    path = Path(value).expanduser()
    if path.is_dir() or not path.parent.is_dir():
        raise ToytreeError("json_file must name a file in an existing directory.")
    return path


def _encode(value):
    """Convert supported scientific result objects without lossy repr fallbacks."""
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, np.generic):
        return _encode(value.item())
    if isinstance(value, float):
        if math.isfinite(value):
            return value
        return {"__type__": "float", "value": str(value)}
    if isinstance(value, ToyTree):
        nodes = []
        for node in value:
            nodes.append(
                {
                    "idx": node.idx,
                    "parent": None if node.up is None else node.up.idx,
                    "children": [child.idx for child in node.children],
                    "features": _encode(
                        {
                            key: getattr(node, key)
                            for key in value.features
                            if hasattr(node, key)
                        }
                    ),
                }
            )
        return {
            "__type__": "ToyTree",
            "newick": value.write(dist_formatter="%.17g", internal_labels=None),
            "edge_features": sorted(value.edge_features),
            "feature_metadata": _encode(value.feature_metadata),
            "nodes": nodes,
        }
    if isinstance(value, NucleotideModel):
        return {
            "__type__": "NucleotideModel",
            "name": value.name,
            "base_frequencies": _encode(value.base_frequencies),
            "exchangeabilities": _encode(value.exchangeabilities),
            "q_matrix": _encode(value.q_matrix),
        }
    if isinstance(value, SiteRateMixture):
        return {
            "__type__": "SiteRateMixture",
            "rates": _encode(value.rates),
            "weights": _encode(value.weights),
            "alpha": _encode(value.alpha),
        }
    if isinstance(value, pd.DataFrame):
        return {
            "__type__": "DataFrame",
            "index": _encode(value.index.tolist()),
            "columns": _encode(value.columns.tolist()),
            "index_names": _encode(value.index.names),
            "column_names": _encode(value.columns.names),
            "dtypes": [str(dtype) for dtype in value.dtypes],
            "data": _encode(value.to_numpy().tolist()),
            "attrs": _encode(value.attrs),
        }
    if isinstance(value, pd.Series):
        return {
            "__type__": "Series",
            "name": _encode(value.name),
            "index": _encode(value.index.tolist()),
            "index_names": _encode(value.index.names),
            "dtype": str(value.dtype),
            "data": _encode(value.tolist()),
            "attrs": _encode(value.attrs),
        }
    if isinstance(value, np.ndarray):
        return {
            "__type__": "ndarray",
            "dtype": str(value.dtype),
            "shape": list(value.shape),
            "data": _encode(value.tolist()),
        }
    if isinstance(value, np.random.Generator):
        return {
            "__type__": "Generator",
            "bit_generator": type(value.bit_generator).__name__,
            "state": _encode(value.bit_generator.state),
        }
    if isinstance(value, np.random.SeedSequence):
        return {"__type__": "SeedSequence", "state": _encode(value.state)}
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, Mapping):
        if all(isinstance(key, str) for key in value):
            return {key: _encode(item) for key, item in value.items()}
        return {
            "__type__": "Mapping",
            "items": [[_encode(k), _encode(v)] for k, v in value.items()],
        }
    if isinstance(value, (list, tuple)):
        return [_encode(item) for item in value]
    if value is pd.NA:
        return {"__type__": "missing"}
    raise TypeError(f"Unsupported inference JSON value: {type(value).__name__}.")


def write_result_json(path, result):
    """Atomically replace the destination only after complete serialization."""
    if path is None:
        return
    payload = {
        "schema": "toytree.infer.result",
        "schema_version": 1,
        "result": _encode(result),
    }
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as stream:
            temporary = Path(stream.name)
            json.dump(payload, stream, allow_nan=False, ensure_ascii=False, indent=2)
            stream.write("\n")
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
