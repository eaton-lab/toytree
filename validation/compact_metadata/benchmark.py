"""Compare pre-compaction Newick, compact Newick and binary on identical trees.

Run from the repository with PYTHONPATH=. The reference is derived by undoing
only the compaction changes in private module copies, never production files.
"""

import argparse
import ast
import gc
import hashlib
import json
import os
import platform
import statistics
import sys
import time
import types
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.io.src.transport.binary import (
    deserialize_tree_binary,
    serialize_tree_binary,
)
from toytree.io.src.trees import _values, newick, writer


class BeforeEarlyOmission(ast.NodeTransformer):
    """Restore the compact writer that encoded values before checking omission."""

    def __init__(self, kind):
        self.kind = kind
        self.removed = []

    def visit_FunctionDef(self, node):
        """Remove only the early helper and avoid registering private APIs."""
        if (
            self.kind == "writer"
            and node.name == "_represented_builtin_before_encoding"
        ):
            self.removed.append("early helper")
            return None
        if self.kind == "writer" and node.name == "write":
            node.decorator_list = []
        return self.generic_visit(node)

    def visit_If(self, node):
        """Restore the original encode-then-check control flow."""
        if (
            self.kind == "writer"
            and "_represented_builtin_before_encoding(" in ast.unparse(node.test)
        ):
            self.removed.append("early omission")
            return None
        return self.generic_visit(node)


class BeforeCompaction(BeforeEarlyOmission):
    """Undo exactly the three compaction changes in executable syntax trees."""

    def __init__(self, kind):
        self.kind = kind
        self.removed = []

    def visit_FunctionDef(self, node):
        """Remove the helper and preserve the original encoder signature."""
        if self.kind == "writer" and node.name == "_represented_builtin":
            self.removed.append("builtin helper")
            return None
        if self.kind == "writer" and node.name == "write":
            node.decorator_list = []  # Do not register the private reference API.
        if self.kind == "values" and node.name == "encode":
            index = [a.arg for a in node.args.kwonlyargs].index("reserved_tokens")
            del node.args.kwonlyargs[index]
            del node.args.kw_defaults[index]
        return super().visit_FunctionDef(node)

    def visit_Call(self, node):
        """Restore the pre-compaction encoding call."""
        if (
            self.kind == "writer"
            and isinstance(node.func, ast.Name)
            and node.func.id == "encode"
        ):
            node.keywords = [k for k in node.keywords if k.arg != "reserved_tokens"]
        return self.generic_visit(node)

    def visit_If(self, node):
        """Remove only the guarded compaction-specific branches."""
        expression = ast.unparse(node.test)
        if self.kind == "writer" and "_represented_builtin(" in expression:
            self.removed.append("builtin omission")
            return None
        if self.kind == "values" and "_SAFE_TEXT.fullmatch" in expression:
            self.removed.append("readable strings")
            return None
        if self.kind == "newick" and "'internal_labels' in hints" in expression:
            self.removed.append("implied empty names")
            return None
        return super().visit_If(node)


def reference_module(module, kind, early=False):
    """Load a guarded private copy without touching ToyTree's public methods."""
    source = Path(module.__file__).read_text()
    transformer = (BeforeEarlyOmission if early else BeforeCompaction)(kind)
    syntax = ast.fix_missing_locations(transformer.visit(ast.parse(source)))
    expected = {
        "writer": [
            "early helper",
            "builtin helper",
            "early omission",
            "builtin omission",
        ],
        "values": ["readable strings"],
        "newick": ["implied empty names"],
    }
    assert transformer.removed == (
        ["early helper", "early omission"] if early else expected[kind]
    ), transformer.removed
    name = f"_benchmark_verbose_{kind}"
    reference = types.ModuleType(name)
    reference.__package__ = "toytree.io.src.trees"
    sys.modules[name] = reference
    exec(compile(syntax, f"<pre-compaction {kind}>", "exec"), reference.__dict__)
    return reference


@contextmanager
def reference_runtime(old_values, old_parser):
    """Switch the two late-bound dependencies outside all measured intervals."""
    if old_values is None:
        yield
        return
    encoder, parser = _values.encode, newick.parse_newick_string
    _values.encode = old_values.encode
    newick.parse_newick_string = old_parser.parse_newick_string
    try:
        yield
    finally:
        _values.encode, newick.parse_newick_string = encoder, parser


def make_tree(size, profile):
    """Reuse the earlier seeded benchmark, with an extra readable-string case."""
    tree = toytree.rtree.unittree(size, seed=123)
    if profile != "basic":
        tree = tree.set_node_data(
            "rate",
            {n.idx: 0.01 + n.idx * 1e-7 for n in tree},
            metadata={"association": "edge", "notes": {"source": "benchmark"}},
        )
        groups = ["forest", "grassland", "wetland", "desert"]
        tree = tree.set_node_data(
            "group",
            {
                n.idx: str(n.idx % 4)
                if profile == "annotated_numeric"
                else groups[n.idx % 4]
                for n in tree
            },
        )
        tree = tree.set_node_data(
            "posterior",
            {
                n.idx: [0.05 + (n.idx % 100) * 0.001, 0.15, 0.8 - (n.idx % 100) * 0.001]
                for n in tree
            },
            metadata={"state_labels": ["A", "B", "C"], "type": "probabilities"},
        )
    return tree


def summary(samples):
    """Keep all samples as well as the median and range in seconds."""
    return {
        "median_s": statistics.median(samples),
        "min_s": min(samples),
        "max_s": max(samples),
        "samples_s": samples,
    }


def timed(function):
    """Collect old cyclic trees first; retain normal GC during the measurement."""
    gc.collect()
    start = time.perf_counter()
    result = function()
    return time.perf_counter() - start, result


def main():
    """Run interleaved warm benchmarks with exact semantic checks outside timing."""
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[10000, 50000])
    parser.add_argument("--reps", type=int, default=5)
    parser.add_argument(
        "--reference", choices=["verbose", "before-early-omission"], default="verbose"
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    assert args.reps > 0 and all(n > 1 for n in args.sizes)
    early = args.reference == "before-early-omission"
    reference_name = "before" if early else "verbose"
    old_writer = reference_module(writer, "writer", early=early)
    old_values = None if early else reference_module(_values, "values")
    old_parser = None if early else reference_module(newick, "newick")
    report = {
        "date_utc": datetime.now(timezone.utc).isoformat(),
        "python": sys.version,
        "platform": platform.platform(),
        "cpu": next(
            (
                line.split(":", 1)[1].strip()
                for line in Path("/proc/cpuinfo").read_text().splitlines()
                if line.startswith("model name")
            ),
            "",
        ),
        "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "load_start": os.getloadavg(),
        "versions": {
            "toytree": toytree.__version__,
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
        "source_sha256": {
            m.__name__: hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest()
            for m in (writer, newick, _values)
        },
        "seed": 123,
        "repetitions": args.reps,
        "warmups": 1,
        "reference": (
            "Private AST copy undoes only early annotation omission."
            if early
            else "Private AST copies undo only compact builtin omission, readable "
            "string encoding, and implied internal names."
        ),
        "timing": (
            "Serialization includes UTF-8 encoding to bytes; parsing includes "
            "UTF-8 decoding and public toytree.tree parsing. GC enabled, explicit "
            "gc.collect outside timing. No disk I/O, CLI startup, or tree operations."
        ),
        "rows": [],
    }
    modes = [reference_name, "compact", "binary"]
    for size in args.sizes:
        for profile in ["basic", "annotated_numeric", "annotated_text"]:
            tree = make_tree(size, profile)
            features = sorted(set(tree.features) - {"idx", "height"})

            def write_current():
                return tree.write(features=features, include_metadata=True).encode()

            def write_old():
                return old_writer.write(
                    tree, features=features, include_metadata=True
                ).encode()

            writes = {
                reference_name: write_old,
                "compact": write_current,
                "binary": lambda: serialize_tree_binary(tree),
            }
            payloads = {}
            samples = {m: {"write": [], "read": []} for m in modes}
            # Warm each serializer, then verify every decoded representation by
            # its deterministic compact output, including metadata and all data.
            compact = write_current()
            for mode in modes:
                if mode == reference_name:
                    with reference_runtime(old_values, old_parser):
                        payloads[mode] = writes[mode]()
                        restored = toytree.tree(payloads[mode].decode())
                else:
                    payloads[mode] = writes[mode]()
                    restored = (
                        deserialize_tree_binary(payloads[mode])
                        if mode == "binary"
                        else toytree.tree(payloads[mode].decode())
                    )
                assert (
                    restored.write(features=features, include_metadata=True).encode()
                    == compact
                )
                del restored
            if early:
                assert payloads[reference_name] == payloads["compact"]
            reads = {
                mode: (lambda mode=mode: toytree.tree(payloads[mode].decode()))
                for mode in [reference_name, "compact"]
            }
            reads["binary"] = lambda: deserialize_tree_binary(payloads["binary"])
            for rep in range(args.reps):
                order = modes[rep % 3 :] + modes[: rep % 3]
                if rep % 2:
                    order = list(reversed(order))
                for operation, functions in [("write", writes), ("read", reads)]:
                    for mode in order:
                        if mode == reference_name:
                            with reference_runtime(old_values, old_parser):
                                elapsed, result = timed(functions[mode])
                        else:
                            elapsed, result = timed(functions[mode])
                        samples[mode][operation].append(elapsed)
                        if operation == "write":
                            assert result == payloads[mode]
                        else:
                            assert result.nnodes == tree.nnodes
                            assert result.feature_metadata == tree.feature_metadata
                        del result
                print(f"{size} {profile}: repetition {rep + 1}/{args.reps}", flush=True)
            row = {
                "tips": size,
                "nodes": tree.nnodes,
                "profile": profile,
                "verified_exact_semantic_roundtrip": True,
                "formats": {},
            }
            for mode in modes:
                row["formats"][mode] = {
                    "bytes": len(payloads[mode]),
                    "sha256": hashlib.sha256(payloads[mode]).hexdigest(),
                    **{op: summary(samples[mode][op]) for op in ("write", "read")},
                }
            report["rows"].append(row)
            report["load_latest"] = os.getloadavg()
            args.output.write_text(json.dumps(report, indent=2) + "\n")
            print(json.dumps(row), flush=True)
            tree = payloads = compact = None
            gc.collect()


if __name__ == "__main__":
    main()
