"""Record fit matrix sizes, numerical residuals, and solver checks separately."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import toytree


def run():
    """Check the benchmark topologies without including reports in fit timings."""
    rows = []
    for n in [30, 100, 300, 500]:
        for shape in ["balanced", "unbalanced"]:
            tree = (
                toytree.rtree.imbtree(n, treeheight=0.1)
                if shape == "unbalanced"
                else toytree.rtree.unittree(n, treeheight=0.1, seed=41)
            )
            row = dict(n=n, shape=shape)
            try:
                tree.copy()
                matrix = tree.distance.get_tip_distance_matrix(df=True)
                result = toytree.infer.fit_distance_tree(tree, matrix, full=True)
                row.update(
                    solver=result["solver"],
                    rmse=result["diagnostics"]["rmse"],
                    max_abs_error=result["diagnostics"]["max_abs_error"],
                )
            except Exception as exc:
                row["error"] = f"{type(exc).__name__}: {exc}"
            rows.append(row)
            Path(__file__).with_name("fit-checks.json").write_text(
                json.dumps(rows, indent=2) + "\n"
            )


if __name__ == "__main__":
    run()
