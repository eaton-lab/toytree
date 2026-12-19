"""Broader solver probes retain all convergence failures and score discrepancies."""

import json
import os
import time
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
import numpy as np
import toytree
from validation.direct_branch.prototype import fit
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

rows = []
for size in [8, 30]:
    for shape in ["baltree", "imbtree"]:
        tree = getattr(toytree.rtree, shape)(size, treeheight=0.4).unroot()
        for family in ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"]:
            options = (
                {}
                if family in ["JC69", "K80"]
                else dict(base_frequencies=[0.3, 0.1, 0.4, 0.2])
            )
            if family == "GTR":
                options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
            model = toytree.infer.NucleotideModel(family, **options)
            for mixname, mixture in [
                ("single", None),
                ("invariant", toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])),
                ("gamma", toytree.infer.SiteRateMixture.discrete_gamma(0.7)),
            ]:
                alignment = tree.pcm.simulate_sequence_alignment(
                    500,
                    model=model,
                    rate_mixture=mixture,
                    seed=14,
                    return_type="alignment",
                )
                chars = alignment.to_numpy()
                chars[0, ::7] = "R"
                chars[:, ::17] = "N"
                alignment = toytree.Alignment(chars, names=alignment.names)
                start = tree.copy()
                for node in start:
                    node._dist *= 1.4
                start._update()
                original = start.write(dist_formatter="%.17g")
                row = dict(size=size, shape=shape, family=family, mixture=mixname)
                for mode in ["current", "direct"]:
                    begin = time.perf_counter()
                    try:
                        if mode == "current":
                            result = toytree.infer.fit_sequence_tree(
                                start,
                                alignment,
                                model=model,
                                rate_mixture=mixture,
                                full=True,
                            )
                            output, report = (
                                result["tree"],
                                dict(score=result["log_likelihood"], verified=True),
                            )
                        else:
                            output, report = fit(start, alignment, model, mixture)
                        context = _SequencePruning(
                            output, alignment, model, "likelihood", mixture
                        )
                        score = float(
                            context.evaluate(np.array([n.dist for n in output]))[0]
                            @ context.counts
                        )
                        assert abs(score - report["score"]) < 1e-7
                        assert start.get_topology_id() == output.get_topology_id()
                        assert start.write(dist_formatter="%.17g") == original
                        row[mode] = dict(
                            report=report, seconds=time.perf_counter() - begin
                        )
                    except Exception as exc:
                        row[mode] = dict(
                            error=f"{type(exc).__name__}: {exc}",
                            seconds=time.perf_counter() - begin,
                        )
                if "report" in row["current"] and "report" in row["direct"]:
                    row["gap"] = (
                        row["direct"]["report"]["score"]
                        - row["current"]["report"]["score"]
                    )
                rows.append(row)
                Path(__file__).with_suffix(".json").write_text(
                    json.dumps(rows, indent=2) + "\n"
                )
                print(
                    size,
                    shape,
                    family,
                    mixname,
                    row.get("gap"),
                    row["direct"].get("report", {}).get("verified"),
                    flush=True,
                )
