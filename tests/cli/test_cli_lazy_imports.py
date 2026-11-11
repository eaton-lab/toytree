#!/usr/bin/env python

"""Regression tests for CLI lazy-loading behavior."""

from __future__ import annotations

import json
import subprocess
import sys

HEAVY_PREFIXES = (
    "toytree.core",
    "toytree.mod",
    "toytree.io",
    "toytree.distance",
    "toytree.infer",
    "toytree.pcm",
    "numpy",
    "pandas",
    "toyplot",
)

MULTITREE_HEAVY_PREFIXES = (
    "numpy",
    "pandas",
    "toyplot",
    "loguru",
    "toytree.drawing",
)


def _run_python(code: str) -> str:
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr
    return proc.stdout


def _parse_heavy_list(stdout: str) -> list[str]:
    lines = [i.strip() for i in stdout.splitlines() if i.strip()]
    marker = [i for i in lines if i.startswith("JSON:")]
    assert marker, stdout
    return json.loads(marker[-1].split("JSON:", 1)[1])


def test_import_main_does_not_eager_import_heavy_modules():
    """Importing CLI main should not import heavy runtime modules."""
    code = r"""
import json
import sys
import toytree.cli.main  # noqa: F401
heavy = [i for i in sys.modules if i.startswith(tuple(%s))]
print("JSON:" + json.dumps(sorted(heavy)))
""" % (repr(HEAVY_PREFIXES),)
    heavy = _parse_heavy_list(_run_python(code))
    assert heavy == []


def test_import_toytree_does_not_eager_import_heavy_modules():
    """Importing top-level toytree should not import heavy subpackages."""
    code = r"""
import json
import sys
import toytree  # noqa: F401
heavy = [i for i in sys.modules if i.startswith(tuple(%s))]
print("JSON:" + json.dumps(sorted(heavy)))
""" % (repr(HEAVY_PREFIXES),)
    heavy = _parse_heavy_list(_run_python(code))
    assert heavy == []


def test_import_toytree_data_does_not_eager_import_toyplot():
    """Importing toytree.data should not import toyplot or drawing modules."""
    code = r"""
import json
import sys
import toytree.data  # noqa: F401
mods = [
    i for i in sys.modules
    if i.startswith("toyplot") or i.startswith("toytree.drawing")
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_data_mapping_attrs_do_not_import_toyplot_until_called():
    """Resolving data mapping helpers should stay lightweight until call-time."""
    code = r"""
import json
import sys
import toytree.data as data
_ = data.get_color_mapped_feature
_ = data.get_color_mapped_values
mods = [
    i for i in sys.modules
    if i.startswith("toyplot") or i.startswith("toytree.color")
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_tree_mapping_method_attrs_do_not_import_toyplot_until_called():
    """Resolving ToyTree mapping methods should stay lightweight until call-time."""
    code = r"""
import json
import sys
import toytree
tree = toytree.tree("((a,b),c);")
_ = tree.get_color_mapped_feature
_ = tree.get_range_mapped_feature
mods = [
    i for i in sys.modules
    if i.startswith("toyplot") or i.startswith("toytree.color")
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_data_mapping_attr_stays_lightweight():
    """Supported data mapping helpers should remain lazy."""
    code = r"""
import importlib
import json
import sys
data = importlib.import_module("toytree.data")
_ = data.get_color_mapped_feature
_ = data.get_color_mapped_feature
mods = [
    i for i in sys.modules
    if i.startswith("toyplot") or i.startswith("toytree.color")
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr
    mods = _parse_heavy_list(proc.stdout)
    assert mods == []
    assert proc.stderr == ""


def test_import_toytree_annotate_stays_lightweight():
    """Importing the annotate package should not import toyplot eagerly."""
    code = r"""
import json
import sys
import toytree.annotate  # noqa: F401
mods = [
    i for i in sys.modules
    if i.startswith("toyplot") or i.startswith("toytree.drawing")
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_import_core_multitree_stays_lightweight():
    """Importing `toytree.core.multitree` should avoid heavy draw deps."""
    code = r"""
import json
import sys
import toytree.core.multitree  # noqa: F401
heavy = [i for i in sys.modules if i.startswith(tuple(%s))]
print("JSON:" + json.dumps(sorted(heavy)))
""" % (repr(MULTITREE_HEAVY_PREFIXES),)
    heavy = _parse_heavy_list(_run_python(code))
    assert heavy == []


def test_import_toytree_multitree_attr_stays_lightweight():
    """Touching `toytree.MultiTree` should not import draw-time modules."""
    code = r"""
import json
import sys
import toytree
_ = toytree.MultiTree
heavy = [i for i in sys.modules if i.startswith(tuple(%s))]
print("JSON:" + json.dumps(sorted(heavy)))
""" % (repr(MULTITREE_HEAVY_PREFIXES),)
    heavy = _parse_heavy_list(_run_python(code))
    assert heavy == []


def test_help_screens_do_not_import_heavy_modules():
    """Help parsing should keep heavy modules unloaded."""
    code = r"""
import json
import sys
import toytree.cli.main as main
for cmd in (
    "prune -h", "prune --schema",
    "collapse -h", "collapse --schema", "collapse",
    "-h", "view -h", "draw -h", "root", "root -h", "root mad -h", "root dlc -h",
    "rtree -h", "rtree", "rtree simulate-branch-rates -h",
    "rtree bd-process -h", "anc-state ctmc -h", "anc-state conjunctive -h",
):
    try:
        main.main(cmd)
    except SystemExit:
        pass
heavy = [i for i in sys.modules if i.startswith(tuple(%s))]
print("JSON:" + json.dumps(sorted(heavy)))
""" % (repr(HEAVY_PREFIXES),)
    heavy = _parse_heavy_list(_run_python(code))
    assert heavy == []


def test_rtree_runtime_imports_only_metadata_writer_and_validator():
    """Metadata output imports its validator, without broader IO services."""
    code = r"""
import contextlib
import io
import json
import sys
import toytree.cli.main as main
with contextlib.redirect_stdout(io.StringIO()):
    main.main("rtree random-topology -n 6 --seed 1")
mods = [i for i in sys.modules if i.startswith("toytree.io")]
print("JSON:" + json.dumps(sorted(mods)))
"""
    heavy = _parse_heavy_list(_run_python(code))
    assert heavy == [
        "toytree.io",
        "toytree.io.src",
        "toytree.io.src.trees",
        "toytree.io.src.trees._schema",
        "toytree.io.src.trees._text",
        "toytree.io.src.trees.writer",
    ]


def test_import_toytree_io_does_not_import_parse_stack():
    """Importing toytree.io should not eagerly import parse modules."""
    code = r"""
import json
import sys
import toytree.io  # noqa: F401
mods = [i for i in sys.modules if i.startswith("toytree.io")]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == ["toytree.io"]


def test_import_io_writer_does_not_import_parse_stack():
    """Importing io writer should avoid parse/treeio/mtreeio modules."""
    code = r"""
import json
import sys
import toytree.io.src.trees.writer  # noqa: F401
mods = [i for i in sys.modules if i.startswith("toytree.io")]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == [
        "toytree.io",
        "toytree.io.src",
        "toytree.io.src.trees",
        "toytree.io.src.trees._text",
        "toytree.io.src.trees.writer",
    ]


def test_import_toytree_utils_stays_lazy():
    """Importing toytree.utils should not pull in optional helper modules."""
    code = r"""
import json
import sys
import toytree.utils  # noqa: F401
mods = [
    i for i in sys.modules
    if (
        i.startswith("toyplot")
        or i == "toytree.utils.src.browser"
        or i == "toytree.utils.src.exceptions"
        or i == "toytree.utils.src.scrollable_canvas"
        or i == "toytree.utils.src.style_axes"
    )
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_tree_copy_and_root_avoid_plotting_stack_imports():
    """Copying and rooting trees should not import annotate/drawing/toyplot."""
    code = r"""
import json
import sys
import toytree

tree = toytree.tree("((a,b),c);")
_ = tree.copy()
_ = tree.root("a")
mods = [
    i for i in sys.modules
    if (
        i.startswith("toyplot")
        or i.startswith("toytree.annotate")
        or i.startswith("toytree.drawing")
    )
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_plain_newick_parse_avoids_optional_heavy_modules():
    """Plain Newick parsing should avoid optional heavy imports."""
    code = r"""
import json
import sys
import toytree

toytree.tree("((a,b),c);")
mods = [
    i for i in sys.modules
    if (
        i.startswith("numpy")
        or i.startswith("pandas")
        or i.startswith("toyplot")
        or i == "toytree.io.src.trees.nexus"
        or i == "toytree.utils.src.browser"
        or i == "toytree.utils.src.logger_setup"
        or i == "toytree.utils.src.scrollable_canvas"
        or i == "toytree.utils.src.style_axes"
    )
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_unittree_runtime_does_not_import_penalized_pseudolikelihood_stack():
    """Executing unittree generation should not import PL optimization modules."""
    code = r"""
import contextlib
import io
import json
import sys
import toytree.cli.main as main
with contextlib.redirect_stdout(io.StringIO()):
    main.main("rtree unittree -n 6 --seed 1")
mods = [
    i for i in sys.modules
    if i.startswith("toytree.mod._src.penalized_pseudolikelihood")
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    heavy = _parse_heavy_list(_run_python(code))
    assert heavy == []


def test_rtree_runtime_does_not_import_logger_stack_by_default():
    """Default rtree runtime should not import logger setup or loguru."""
    code = r"""
import contextlib
import io
import json
import sys
import toytree.cli.main as main
with contextlib.redirect_stdout(io.StringIO()):
    main.main("rtree unittree -n 6 --seed 1")
mods = [
    i for i in sys.modules
    if (i == "toytree.utils.src.logger_setup") or i.startswith("loguru")
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_anc_runtime_does_not_import_logger_stack_by_default():
    """Default anc runtime should not import logger setup or loguru."""
    code = r"""
import contextlib
import io
import json
import pathlib
import sys
import tempfile
import toytree.cli.main as main

path = pathlib.Path(tempfile.mkdtemp()) / "tree.nwk"
path.write_text("((a[&X=A]:1,b[&X=B]:1):1,c[&X=A]:1);\n", encoding="utf-8")
with contextlib.redirect_stdout(io.StringIO()):
    main.main(f"anc-state ctmc -i {path} -f X -n 2 -m ER")
mods = [
    i for i in sys.modules
    if (i == "toytree.utils.src.logger_setup") or i.startswith("loguru")
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_view_runtime_does_not_import_graphics_or_logger_stack_by_default():
    """View runtime should avoid graphics and logger modules by default."""
    code = r"""
import contextlib
import io
import json
import sys
import toytree.cli.main as main
with contextlib.redirect_stdout(io.StringIO()):
    main.main("view -i ((a,b),c);")
mods = [
    i for i in sys.modules
    if (
        i.startswith("toyplot")
        or i.startswith("toytree.drawing")
        or i == "toytree.utils.src.logger_setup"
        or i.startswith("loguru")
    )
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_view_ladderize_and_heavy_runtime_avoids_mod_graphics_and_logger_stack():
    """View ladderize and heavy selectors should stay on the light path."""
    code = r"""
import contextlib
import io
import json
import sys
import toytree.cli.main as main
with contextlib.redirect_stdout(io.StringIO()):
    main.main("view -i ((a,b)95,c); --ladderize --heavy support>50")
mods = [
    i for i in sys.modules
    if (
        i.startswith("toytree.mod")
        or i.startswith("toyplot")
        or i.startswith("toytree.drawing")
        or i == "toytree.utils.src.logger_setup"
        or i.startswith("loguru")
    )
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []


def test_touching_discrete_pcm_attr_does_not_import_phylolinalg_stack():
    """Accessing discrete CTMC API should not import PGLS/PGLM dependencies."""
    code = r"""
import json
import sys
import toytree

tree = toytree.tree("((a,b),c);")
_ = tree.pcm.infer_ancestral_states_discrete_ctmc
mods = [
    i for i in sys.modules
    if i.startswith("statsmodels") or i.startswith("toytree.pcm.src.regression")
]
print("JSON:" + json.dumps(sorted(mods)))
"""
    mods = _parse_heavy_list(_run_python(code))
    assert mods == []
