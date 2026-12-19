"""Verify the documented conjunctive-to-HyPhy export pipeline."""

import io
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from collections import Counter
from contextlib import redirect_stdout

import pytest

import toytree
from toytree.cli._anc_state_cli import get_parser_anc_state
from toytree.cli.main import main


def _hyphy_help_pipeline(help_text):
    """Extract one shell example, excluding subsequent prose and examples."""
    lines = help_text.replace("\\\n", "").splitlines()
    matches = [
        line[2:]
        for line in lines
        if line.startswith("$ ") and "-o HYPHY.nwk" in line
    ]
    assert len(matches) == 1, "Expected exactly one HyPhy export help example"
    return matches[0]


@pytest.mark.parametrize("continued", [False, True])
@pytest.mark.parametrize(
    "suffix",
    [
        "",
        "\n\nWorkflow and example inputs\n---------------------------\n"
        "https://eaton-lab.org/toytree/cli-analysis/#export-branch-groups-for-hyphy\n",
        "\n$ toytree io -i OTHER.nwk -x\n",
    ],
)
def test_help_pipeline_extraction_stops_at_command_boundary(continued, suffix):
    """Keep both pipeline stages while excluding a footer or following command."""
    first = "toytree anc-state conjunctive -i TREE.nwk --feature habitat"
    second = "toytree io -x --write-single-feature habitat_anc -o HYPHY.nwk"
    separator = " \\\n  | " if continued else " | "
    text = "Examples\n--------\n$ " + first + separator + second + suffix
    pipeline = _hyphy_help_pipeline(text)
    assert [shlex.split(stage) for stage in pipeline.split(" | ")] == [
        shlex.split(first), shlex.split(second),
    ]


@pytest.fixture
def exported(tmp_path, monkeypatch):
    """Execute the exact two-stage pipeline displayed in the method's help."""
    tree = toytree.tree("(((a:1,b:1):1,c:2):1,(d:1,e:1):2);")
    tree = tree.set_node_data(
        "habitat",
        {
            "a": "forest",
            "b": "forest",
            "c": "grassland",
            "d": "grassland",
            "e": "grassland",
        },
    )
    tree.write(tmp_path / "TREE.nwk", features=["habitat"], include_metadata=True)
    monkeypatch.chdir(tmp_path)
    help_output = io.StringIO()
    with redirect_stdout(help_output), pytest.raises(SystemExit):
        get_parser_anc_state().parse_args(["conjunctive", "--help"])
    example = _hyphy_help_pipeline(help_output.getvalue())
    stages = example.split(" | ")
    assert len(stages) == 2
    payload = ""
    for command in stages:
        tokens = shlex.split(command)
        assert tokens[0] == "toytree"
        monkeypatch.setattr(
            sys, "stdin", io.TextIOWrapper(io.BytesIO(payload.encode()))
        )
        out = io.StringIO()
        with redirect_stdout(out):
            assert main(shlex.join(tokens[1:])) == 0
        payload = out.getvalue()
    return tmp_path / "HYPHY.nwk"


def test_help_pipeline_exports_only_curly_tags(exported):
    """Retain tree lengths and all labels without transport metadata comments."""
    text = exported.read_text()
    assert text.strip() == (
        "(((a{forest}:1,b{forest}:1){forest}:1,c{grassland}:2):1,"
        "(d{grassland}:1,e{grassland}:1){grassland}:2);"
    )
    assert "[" not in text
    # ToyTree intentionally auto-extracts traits only for fully tagged trees.
    # Verify the underlying topology/lengths independently of that heuristic;
    # the HyPhy reader below checks the actual partially tagged input.
    parsed = toytree.tree(re.sub(r"\{[^{}]*\}", "", text))
    assert parsed.write() == "(((a:1,b:1):1,c:2):1,(d:1,e:1):2);"
    assert Counter(re.findall(r"\{([^{}]*)\}", text)) == {
        "forest": 3, "grassland": 4,
    }


@pytest.mark.parametrize("rooted", [False, True])
def test_export_with_hyphy_reader(exported, rooted):
    """When available, verify tags with HyPhy's actual annotated-tree reader."""
    binary = os.environ.get("HYPHY_BINARY") or shutil.which("hyphy")
    if not binary:
        pytest.skip("Set HYPHY_BINARY or install hyphy for the interoperability check")
    script = exported.parent / "read.bf"
    script.write_text(
        'LoadFunctionLibrary("libv3/tasks/trees.bf");\n'
        + ("ACCEPT_ROOTED_TREES = 1;\n" if rooted else "")
        + f'fscanf({json.dumps(str(exported))}, "Raw", tree_string);\n'
        + "result = trees.LoadAnnotatedTopology(tree_string);\n"
        + 'fprintf(stdout, result["model_map"]);\n'
    )
    proc = subprocess.run(
        [binary, str(script)],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert proc.returncode == 0, proc.stderr
    groups = json.loads(proc.stdout)
    assert {name: groups[name] for name in "abcde"} == {
        "a": "forest",
        "b": "forest",
        "c": "grassland",
        "d": "grassland",
        "e": "grassland",
    }
    expected = {"forest": 3, "grassland": 4}
    if rooted:
        expected[""] = 1
    # The root itself is not a branch; default unrooting also suppresses one
    # root-adjacent branch, which is untagged in this specific fixture.
    assert Counter(groups.values()) == expected
