"""Generate versioned ape fixtures; ordinary tests read the saved JSON."""

import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent


def run():
    """Run ape on a named alignment with transitions, transversions and gaps."""
    base = "ACGT" * 12
    alignment = {
        "alpha": base,
        "beta": "GCGTACGA" + base[8:],
        "gamma": "ACAT" + base[4:20] + "N-R?" + base[24:],
        "delta": base[:12] + "TCGT" + base[16:36] + "ACGA" + base[40:],
    }
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        pd.DataFrame(list(alignment.items()), columns=["taxon", "sequence"]).to_csv(
            path / "alignment.csv", index=False
        )
        subprocess.run(
            ["Rscript", str(HERE / "reference.R"), str(path / "alignment.csv"), tmp],
            check=True,
        )
        cases = []
        for model, rmodel in [("p", "raw"), ("JC69", "JC69"), ("K80", "K80")]:
            for deletion in ["pairwise", "complete"]:
                frame = pd.read_csv(path / f"{rmodel}-{deletion}.csv", index_col=0)
                assert list(frame.index) == list(alignment)
                cases.append(
                    dict(
                        model=model, deletion=deletion, distances=frame.values.tolist()
                    )
                )
        result = dict(
            ape_version=(path / "ape-version.txt").read_text().strip(),
            alignment=alignment,
            cases=cases,
        )
        (HERE / "references.json").write_text(json.dumps(result, indent=2) + "\n")
        result["base_frequencies"] = [0.4, 0.1, 0.2, 0.3]
        result["cases"] = [
            dict(
                model=model,
                deletion=deletion,
                distances=pd.read_csv(
                    path / f"{model}-{deletion}.csv", index_col=0
                ).values.tolist(),
            )
            for model in ["F81", "TN93"]
            for deletion in ["pairwise", "complete"]
        ]
        (HERE / "composition_references.json").write_text(
            json.dumps(result, indent=2) + "\n"
        )


if __name__ == "__main__":
    run()
