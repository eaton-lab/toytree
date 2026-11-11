"""Check that public integration reproduces saved held-out prototype decisions."""

import json
import warnings
from pathlib import Path

from study import prior

import toytree

BASE = Path(__file__).parent
rows = []
for name in (
    "12-short_internal-41-random-adaptive",
    "6-unequal_gamma-53-random-adaptive",
):
    saved = json.loads((BASE / (name + ".json")).read_text())
    c = saved["config"]
    _, aln, mix, starts = prior.data(c["n"], c["scenario"], c["seed"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = toytree.infer.search_sequence_tree_perturb(
            starts[c["start"]],
            aln,
            rate_mixture=mix,
            allocation="adaptive",
            max_rounds=30,
            max_evaluations=saved["proposal_limit"],
            max_refits=saved["refit_limit"],
            n_perturbations=2,
            perturbation_steps=3,
            seed=c["seed"] + 300,
            full=True,
        )
    actual = prior.score(result["tree"], aln, mix)
    assert abs(actual - saved["score"]) < 1e-7
    assert result["tree"].get_topology_id() == saved["topology"]
    for key in ("proposals", "full_refits"):
        assert result[key] == saved[key]
    chunks = result["attempts"].reset_index().to_dict("records")
    assert len(chunks) == len(saved["chunks"])
    for a, b in zip(chunks, saved["chunks"]):
        for key in (
            "start",
            "kind",
            "proposal_limit",
            "refit_limit",
            "proposals",
            "full_refits",
            "continue_eligible",
            "accepted",
            "stop_reason",
            "search_complete",
        ):
            assert a[key] == b[key], (key, a[key], b[key])
    rows.append(
        dict(
            case=name,
            score_difference=actual - saved["score"],
            identical_decisions=True,
            proposals=result["proposals"],
            full_refits=result["full_refits"],
        )
    )
(BASE / "public-compatibility.json").write_text(json.dumps(rows, indent=2) + "\n")
print(rows)
