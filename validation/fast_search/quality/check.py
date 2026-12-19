"""Compare rescored quality endpoints, retaining failures and inferior results."""

import csv
import json
from pathlib import Path

import toytree

base = Path(__file__).parent
cases = json.loads((base / "inputs/manifest.json").read_text())
checked = json.loads((base / "results/checked-summary.json").read_text())
rows = []
for case in cases:
    dataset = case["dataset"]
    audited = {r["mode"]: r for r in checked["rows"] if r["dataset"] == dataset}
    row = dict(
        dataset=dataset, scenario=case["scenario"], starting_rf=case["starting_rf"]
    )
    if not all(audited[m].get("success") for m in ("standard", "fast", "phangorn")):
        row.update(usable=False, outcomes=audited)
        rows.append(row)
        continue
    records = {}
    for mode in ("standard", "fast", "phangorn"):
        prefix = base / "results" / f"{dataset}-{mode}-0"
        if mode == "phangorn":
            with prefix.with_suffix(".tsv").open() as handle:
                records[mode] = next(csv.DictReader(handle, delimiter="\t"))
        else:
            records[mode] = json.loads(prefix.with_suffix(".json").read_text())
    fast = toytree.tree(records["fast"]["tree"])
    row.update(
        usable=True,
        rf_to_truth={m: audited[m]["rf"] for m in audited},
        errors=records["fast"]["errors"],
        warnings=records["fast"]["warnings"],
        **{
            f"fast_minus_{m}": audited["fast"]["score"] - audited[m]["score"]
            for m in ("standard", "phangorn")
        },
        **{
            f"fast_vs_{m}_rf": fast.distance.get_treedist_rf(
                toytree.tree(records[m]["tree"])
            )
            for m in ("standard", "phangorn")
        },
    )
    for mode in ("standard", "phangorn"):
        tolerance = 1e-6 + 1e-10 * abs(audited[mode]["score"])
        row[f"lower_than_{mode}"] = row[f"fast_minus_{mode}"] < -tolerance
    rows.append(row)
report = dict(
    cases=len(rows),
    usable=sum(r["usable"] for r in rows),
    rows=rows,
    lower_than_standard=sum(r.get("lower_than_standard", False) for r in rows),
    lower_than_phangorn=sum(r.get("lower_than_phangorn", False) for r in rows),
    different_topology_standard=sum(bool(r.get("fast_vs_standard_rf")) for r in rows),
    different_topology_phangorn=sum(bool(r.get("fast_vs_phangorn_rf")) for r in rows),
    parity_established=False,
)
(base / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps({k: v for k, v in report.items() if k != "rows"}, indent=2))
for row in rows:
    if not row["usable"] or row["lower_than_standard"] or row["lower_than_phangorn"]:
        print(row)
