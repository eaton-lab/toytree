"""Exercise a wheel/sdist installation with checkout imports excluded (-I)."""

from __future__ import annotations

import importlib.abc
import importlib.metadata
import sys
import tempfile
import xml.etree.ElementTree as xml
from pathlib import Path


class NoOptionalBackends(importlib.abc.MetaPathFinder):
    """Exercise the base installation without optional compute or export packages."""

    def find_spec(self, fullname, path=None, target=None):
        """Reject optional imports even if a build runner has them installed."""
        if fullname.split(".")[0] in {
            "numba",
            "torch",
            "pyro",
            "cairosvg",
            "cairocffi",
        }:
            raise ModuleNotFoundError(fullname)
        return None


sys.meta_path.insert(0, NoOptionalBackends())
import toytree  # noqa: E402

checkout = Path(__file__).resolve().parents[1]
assert not Path(toytree.__file__).resolve().is_relative_to(checkout), toytree.__file__
assert importlib.metadata.version("toytree") == toytree.__version__
tree = toytree.tree("((a:1,b:1):1,c:2,d:2);")
tree.set_node_data("rate", {"a": 2.0}, metadata={"association": "edge"}, inplace=True)
parsed = toytree.tree(tree.write(features=["rate"], include_metadata=True))
assert "rate" in parsed.edge_features
assert parsed.get_nodes("a")[0].rate == 2.0
model = toytree.infer.NucleotideModel("JC69")
alignment = tree.mod.edges_scale_to_root_height(0.2).pcm.simulate_sequence_alignment(
    nsites=200,
    model=model,
    seed=42,
)
result = toytree.infer.infer_distance_tree(alignment, full=True)
assert set(result["tree"].get_tip_labels()) == set(tree.get_tip_labels())
assert "diagnostics" in result
consensus = toytree.infer.consensus_tree([tree, tree.copy()])
assert consensus.ntips == 4
canvas, _, _ = tree.draw(width=400, height=250)
with tempfile.TemporaryDirectory() as tmp:
    for extension in ("html", "svg"):
        path = Path(tmp) / f"tree.{extension}"
        toytree.save(canvas, path)
        root = xml.parse(path).getroot()
        labels = {"".join(node.itertext()) for node in root.findall(".//{*}text")}
        assert set(tree.get_tip_labels()) <= labels, (extension, labels)
assert not toytree.io.check_export_dependencies()["ok"]
print(
    f"Installed toytree {toytree.__version__} passed I/O, metadata, inference, "
    "consensus, and HTML/SVG export checks without optional backends."
)
