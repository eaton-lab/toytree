"""Execute installed ancestral-state help examples with appropriate typed inputs.

Run with the repository's development Python. Temporary inputs, help text and
stderr logs are retained outside the checkout; the final JSON prints that path.
No sampling budgets, scientific defaults or help commands are replaced.
"""

import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import toytree
from toytree.cli._anc_state_cli import METHODS, get_parser_anc_state


def main():
    """Build input fixtures and execute all rendered method examples."""
    root = Path(tempfile.mkdtemp(prefix="anc-help-examples-"))
    env = dict(
        os.environ,
        PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"],
        OPENBLAS_NUM_THREADS="1",
    )
    count = 0
    for method in METHODS:
        work = root / method
        work.mkdir()
        tree = toytree.rtree.unittree(8, seed=12)
        continuous = method in {
            "continuous",
            "continuous-regime",
            "multivariate-continuous",
            "pic",
            "pgls",
        }
        for name, values in {
            "X": [0.2, 1.5, -0.8, 3.1, 1.8, -0.3, 0.6, 2.4]
            if continuous
            else ["B", "B", "A", "B", "A", "A", "B", "A"],
            "Y": [1.1, -0.4, 2.3, 0.5, -1.8, 0.9, 1.6, 0.3]
            if continuous
            else ["A", "B", "B", "A", "A", "B", "A", "B"],
            "habitat": [
                "forest",
                "forest",
                "grass",
                "forest",
                "grass",
                "grass",
                "forest",
                "grass",
            ],
        }.items():
            tree.set_node_data(
                name,
                dict(enumerate(values)),
                metadata={
                    "type": "categorical",
                    "state_labels": list(dict.fromkeys(values)),
                }
                if isinstance(values[0], str)
                else {},
                inplace=True,
            )
        tree.set_node_data(
            "group",
            {i: "g1" if i % 3 else "g2" for i in range(tree.nnodes)},
            edge=True,
            inplace=True,
        )
        tree.write(
            work / "TREE.nwk",
            features=["X", "Y", "group", "habitat"],
            include_metadata=True,
        )
        parser = get_parser_anc_state()
        action = next(
            a for a in parser._actions if getattr(a, "dest", None) == "method"
        )
        helptext = action.choices[method].format_help()
        (work / "help.txt").write_text(helptext)
        examples = helptext.split("Examples\n--------\n", 1)[1].split(
            "\nWorkflow and example inputs", 1
        )[0]
        for cmd in re.split(r"(?m)^\$ ", examples)[1:]:
            result = subprocess.run(
                ["bash", "-o", "pipefail", "-c", cmd.strip()],
                cwd=work,
                env=env,
                capture_output=True,
                timeout=180,
            )
            (work / f"example-{count}.stderr").write_bytes(result.stderr)
            if result.returncode:
                raise RuntimeError((method, cmd, result.stderr.decode()))
            count += 1
            print(method, count, flush=True)
    print(json.dumps({"examples": count, "workdir": str(root)}))


if __name__ == "__main__":
    main()
