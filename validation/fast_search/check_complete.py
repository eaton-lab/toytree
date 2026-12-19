"""Independently rescore matched outputs and refuse parity with incomplete cases."""

import csv
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration

base = Path(
    sys.argv[1]
    if len(sys.argv) > 1
    else "validation/fast_search/complete_shared_checked"
)
manifest_path = Path(
    os.environ.get(
        "TOYTREE_PARITY_MANIFEST", "validation/fast_search/inputs/manifest.json"
    )
)
cases = {x["dataset"]: x for x in json.loads(manifest_path.read_text())}
metadata_path = base / "implementation.json"
repetitions = (
    json.loads(metadata_path.read_text()).get("repetitions", 5)
    if metadata_path.exists()
    else 5
)
rows = []
for case in cases.values():
    if not (base / (case["dataset"] + ".tsv")).exists():
        continue
    fasta = Path(case["fasta"])
    if not fasta.is_file():
        # Archived manifests retain provenance paths from their original host.
        # A relocated fixture is usable only when its recorded checksum agrees.
        fasta = manifest_path.parent / fasta.name
    if hashlib.sha256(fasta.read_bytes()).hexdigest() != case["sha256"]:
        raise ValueError(f"Alignment checksum mismatch: {fasta}")
    alignment = toytree.io.read_alignment(fasta)
    truth = toytree.tree(case["truth"]) if case.get("truth") is not None else None
    for rep in range(repetitions):
        for mode in ("phangorn", "standard", "fast"):
            prefix = base / f"{case['dataset']}-{mode}-{rep}"
            failure = prefix.with_suffix(".failure.json")
            target = prefix.with_suffix(".tsv" if mode == "phangorn" else ".json")
            if failure.exists():
                rows.append(
                    dict(
                        dataset=case["dataset"],
                        mode=mode,
                        rep=rep,
                        failed=True,
                        failure=json.loads(failure.read_text()),
                    )
                )
                continue
            if not target.exists():
                rows.append(
                    dict(dataset=case["dataset"], mode=mode, rep=rep, missing=True)
                )
                continue
            if mode == "phangorn":
                with target.open() as handle:
                    record = next(csv.DictReader(handle, delimiter="\t"))
                model = toytree.infer.NucleotideModel(
                    "GTR",
                    base_frequencies=[float(record[x]) for x in "ACGT"],
                    exchangeabilities=[
                        float(record[x]) for x in ("AC", "AG", "AT", "CG", "CT", "GT")
                    ],
                )
                alpha = None if record["alpha"] == "NA" else float(record["alpha"])
                success = True
            else:
                record = json.loads(target.read_text())
                if record.get("failed"):
                    rows.append(
                        dict(
                            dataset=case["dataset"],
                            mode=mode,
                            rep=rep,
                            failed=True,
                            failure=record.get("error"),
                        )
                    )
                    continue
                model = toytree.infer.NucleotideModel(
                    "GTR",
                    base_frequencies=record["frequencies"],
                    exchangeabilities=record["exchangeabilities"],
                )
                alpha = record["alpha"]
                success = record["complete"] and not record["errors"]
            mixture = (
                toytree.infer.SiteRateMixture.discrete_gamma(alpha)
                if alpha is not None
                else None
            )
            tree = toytree.tree(record["tree"])
            with search_configuration(SearchConfig()):
                independent = toytree.infer.sequence_tree_loglikelihood(
                    tree, alignment, model=model, rate_mixture=mixture
                )
            reported = float(record["score"])
            np.testing.assert_allclose(independent, reported, atol=1e-6, rtol=1e-10)
            rows.append(
                dict(
                    dataset=case["dataset"],
                    mode=mode,
                    rep=rep,
                    seconds=float(record["seconds"]),
                    score=reported,
                    independent_score=independent,
                    success=success,
                    rf=tree.distance.get_treedist_rf(truth) if truth is not None else None,
                )
            )
summary = {}
for dataset in sorted({r["dataset"] for r in rows}):
    summary[dataset] = {}
    for mode in ("standard", "fast", "phangorn"):
        group = [r for r in rows if r["dataset"] == dataset and r["mode"] == mode]
        valid = [r for r in group if r.get("success")]
        summary[dataset][mode] = dict(
            valid_repetitions=len(valid),
            median_seconds=float(np.median([r["seconds"] for r in valid]))
            if len(valid) == 5
            else None,
            scores=[r["score"] for r in valid],
            rf=[r["rf"] for r in valid],
        )
    fast = summary[dataset]["fast"]["median_seconds"]
    standard = summary[dataset]["standard"]["median_seconds"]
    reference = summary[dataset]["phangorn"]["median_seconds"]
    if fast and reference:
        summary[dataset]["fast_to_phangorn"] = fast / reference
    if fast and standard:
        summary[dataset]["relative_saving"] = 1 - fast / standard
(base / "checked-summary.json").write_text(
    json.dumps(
        dict(
            rows=rows,
            summary=summary,
            primary_panel_complete=(
                set(summary) == set(cases)
                and all(
                    summary[d][m]["valid_repetitions"] == 5
                    for d in summary
                    for m in ("standard", "fast", "phangorn")
                )
            ),
            parity_established=False,
        ),
        indent=2,
    )
    + "\n"
)
print(json.dumps(summary, indent=2))
