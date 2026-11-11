"""Re-evaluate root-study probability diagnostics from immutable fitted draws.

Preserve the original fit manifest, checksums, coordinate diagnostics and tasks.
A separate analysis directory links its archives and records the current
postprocessing source. This permits a diagnostic-only correction to be checked
without refitting or obscuring which implementation generated the chains.
"""

import argparse
import ast
import copy
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold._threshold_ou_model import OUThresholdTreeModel
from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import _probability_summary
from validation.pcm_inference.run_validation import StripDocstrings
from validation.pcm_inference.threshold_ou_study import ROOT, generate, write_json
from validation.pcm_inference.threshold_root_study import (
    calibration_settings,
    score,
    source_record,
)


def analysis_source():
    """Identify numerical postprocessing separately from the saved fitting source."""
    result = source_record()
    path = Path(__file__)
    syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
    result["files"][str(path.relative_to(ROOT))] = hashlib.sha256(
        syntax.encode()
    ).hexdigest()
    result["sha256"] = hashlib.sha256(
        json.dumps(
            {k: result[k] for k in ["files", "environment"]}, sort_keys=True
        ).encode()
    ).hexdigest()
    return result


def reprocess_one(arguments):
    """Recompute probabilities, requiring unchanged means and intact fit archives."""
    task, original, destination, source = arguments
    original, destination = Path(original), Path(destination)
    name = Path(task["path"]).name
    record = json.loads((original / name).read_text())
    if record["task"] != task:
        raise ValueError("Original task configuration changed")
    before = copy.deepcopy(record)
    if not record.get("error") and record["complete"]:
        archive = (original / name).with_suffix(".npz")
        if hashlib.sha256(archive.read_bytes()).hexdigest() != record["draw_sha256"]:
            raise ValueError("Original archive checksum mismatch")
        tree, data, k, settings, _, details = (
            calibration_settings(task["case"])
            if task["panel"] == "calibration"
            else generate(task)
        )
        if details != record["details"] and task["panel"] != "calibration":
            # JSON stringifies observation-dictionary keys; compare canonical JSON.
            from validation.pcm_inference.threshold_ou_study import clean

            if clean(details) != record["details"]:
                raise ValueError("Regenerated observations or tree changed")
        settings = dict(settings)
        model_type = (
            OUThresholdTreeModel
            if settings.pop("model") == "OU"
            else ThresholdTreeModel
        )
        model = model_type(tree, data, k, **settings)
        np.testing.assert_array_equal(model.node_groups, record["node_groups"])
        with np.load(archive) as arrays:
            fit = SimpleNamespace(
                group_liability_draws=arrays["liabilities"],
                threshold_draws=arrays["thresholds"],
                process_draws=arrays["process"] if arrays["process"].size else None,
            )
            _, _, summaries = _probability_summary(model, fit)
        for row in record["probability_diagnostics"]:
            updated = summaries[(int(model.node_groups[row["node"]]), row["state"])]
            np.testing.assert_allclose(updated["mean"], row["mean"], rtol=0, atol=2e-15)
            row.update(updated)
        linked = (destination / name).with_suffix(".npz")
        if not linked.exists():
            linked.symlink_to(archive.resolve())
    changed = []
    for old, new in zip(
        before.get("probability_diagnostics", []),
        record.get("probability_diagnostics", []),
    ):
        if old["fixed"] != new["fixed"] or old["status"] != new["status"]:
            changed.append(
                dict(
                    node=new["node"],
                    state=new["state"],
                    previous_status=old["status"],
                    status=new["status"],
                )
            )
    record.update(postprocessing_source=source["sha256"], diagnostic_changes=changed)
    write_json(destination / name, record)
    return task["id"], changed


def reanalyze(cache, destination, manifest_name="manifest.json", jobs=4):
    """Create a separate diagnostic analysis while retaining every original outcome."""
    cache, destination = Path(cache).resolve(), Path(destination).resolve()
    if cache == destination:
        raise ValueError(
            "Use a separate analysis directory to preserve original records"
        )
    manifest = json.loads((cache / manifest_name).read_text())
    source = analysis_source()
    changed = [
        p
        for p, checksum in manifest["source"]["files"].items()
        if source["files"].get(p) != checksum
    ]
    # The fitter is unchanged; root_study's scoring correction matches archived
    # regime columns to their saved labels instead of assuming A,B ordering.
    allowed = [
        "toytree/pcm/src/threshold/_threshold_probabilities.py",
        "validation/pcm_inference/threshold_root_study.py",
    ]
    if (
        any(p not in allowed for p in changed)
        or source["environment"] != manifest["source"]["environment"]
    ):
        raise ValueError(f"Unexpected numerical source/environment drift: {changed}")
    manifest.update(
        postprocessing_source=source,
        original_cache=str(cache),
        changed_source_files=changed,
    )
    destination.mkdir(parents=True, exist_ok=True)
    target = destination / "manifest.json"
    if target.exists() and json.loads(target.read_text()) != manifest:
        raise ValueError("Analysis source changed; use a fresh destination")
    write_json(target, manifest)
    reference = cache / "references.json"
    if reference.exists():
        write_json(destination / "references.json", json.loads(reference.read_text()))
    arguments = [(t, str(cache), str(destination), source) for t in manifest["tasks"]]
    with ProcessPoolExecutor(jobs) as pool:
        changes = dict(
            f.result()
            for f in as_completed([pool.submit(reprocess_one, a) for a in arguments])
        )
    write_json(destination / "diagnostic-changes.json", changes)
    return manifest, changes


def main():
    """Reprocess stored probabilities and score them without invoking a fitter."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--destination", type=Path, required=True)
    parser.add_argument("--manifest", default="manifest.json")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    manifest, changes = reanalyze(
        args.cache, args.destination, args.manifest, args.jobs
    )
    score(manifest, args.destination, args.output)
    report = json.loads(args.output.read_text())
    report.update(
        postprocessing_source=manifest["postprocessing_source"],
        diagnostic_changes=changes,
        changed_source_files=manifest["changed_source_files"],
    )
    write_json(args.output, report)


if __name__ == "__main__":
    main()
