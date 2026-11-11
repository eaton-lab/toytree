"""Smoke-test the installed wheel from outside the source checkout.

Run with Python -I and the installed target directory as the first argument.
"""

import importlib.util
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import toytree  # noqa: E402
from toytree.network import AdmixtureEvent, parse_network  # noqa: E402

assert Path(toytree.__file__).is_relative_to(Path(sys.argv[1]))
assert toytree.AdmixtureEvent is AdmixtureEvent
assert importlib.util.find_spec("toytree.network.src.network") is None
network = "((a,#H1:::0.2),(b)#H1:::0.8);"
for keep in [True, False]:
    tree, (event,) = parse_network(network, keep)
    assert tree.ntips == (3 if keep else 2)
    assert event.meta["gamma"] == 0.2
    tree.draw(admixture_edges=[event])
print("Installed network imports, parsing, and drawing passed.")
