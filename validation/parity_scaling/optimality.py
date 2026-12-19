"""Compare independent mean-likelihood gradients at saved endpoint parameters."""

import json
import statistics
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.infer.src._shared._edge_groups import edge_groups
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).parent
r = pd.read_csv(base / "phangorn.tsv", sep="\t")
r["epsilon"] = 1e-8
r = pd.concat(
    [r, pd.read_csv(base / "phangorn-strict.tsv", sep="\t")], ignore_index=True
)
rows = []
for case in json.loads((base / "inputs.json").read_text()):
    name = case["dataset"]
    aln = toytree.io.read_alignment(base / f"{name}.fasta")
    sources = [
        dict(**x, program="toytree", epsilon=None)
        for x in json.loads((base / f"{name}-toytree.json").read_text())
    ]
    for _, x in r[r.dataset == name].iterrows():
        sources.append(
            dict(
                program="phangorn",
                epsilon=float(x.epsilon),
                rep=int(x.rep),
                seconds=float(x.seconds),
                score=float(x.score),
                tree=x.tree,
                frequencies=x[["A", "C", "G", "T"]].to_numpy(float).tolist(),
                exchangeabilities=x[["AC", "AG", "AT", "CG", "CT", "GT"]]
                .to_numpy(float)
                .tolist(),
            )
        )
    for src in sources:
        rates = np.array(src["exchangeabilities"])
        np.testing.assert_allclose(
            rates[[0, 2, 3, 5]], rates[0], rtol=1e-12, atol=1e-12
        )
        np.testing.assert_allclose(rates[1], rates[4], rtol=1e-12, atol=1e-12)
        model = toytree.infer.NucleotideModel(
            "HKY85", base_frequencies=src["frequencies"], kappa=rates[1] / rates[0]
        )
        tree = toytree.tree(src["tree"])
        coords = ModelCoordinates(
            model, ("kappa", "base_frequencies"), (0.001, 1000), 1e-6
        )
        ctx = _SequencePruning(tree, aln, model, "likelihood")
        lengths = np.array([n.dist for n in tree])
        site, branch = ctx.evaluate(lengths, True, coords.derivatives(coords.starts))
        score = float(site @ ctx.counts)
        np.testing.assert_allclose(score, src["score"], atol=1e-7, rtol=0)
        groups, _ = edge_groups(tree, tree.get_tip_labels())
        values = []
        gradient = []
        for _, indices in groups:
            edges = lengths[indices]
            total = edges.sum()
            shares = edges / total if total > 0 else np.full(len(edges), 1 / len(edges))
            values.append(total)
            gradient.append(-float(branch[indices] @ shares) / ctx.nsites)
        bounds = np.array([(0.0, 10.0)] * len(groups) + coords.bounds)
        values = np.r_[values, coords.starts]
        gradient = np.r_[gradient, -ctx.model_scores / ctx.nsites]
        projected = gradient.copy()
        projected[(values <= bounds[:, 0] + 1e-8) & (projected > 0)] = 0
        projected[(values >= bounds[:, 1] - 1e-8) & (projected < 0)] = 0
        numeric = None
        largest = int(np.argmax(abs(projected)))
        if largest >= len(groups):
            index = largest - len(groups)
            estimates = []
            for step in (1e-4, 5e-5):
                probes = []
                for sign in (-1, 1):
                    values = coords.starts.copy()
                    values[index] += sign * step
                    ctx.model = coords.decode(values)
                    probes.append(
                        -float(ctx.evaluate(lengths)[0] @ ctx.counts) / ctx.nsites
                    )
                estimates.append((probes[1] - probes[0]) / (2 * step))
            np.testing.assert_allclose(estimates, gradient[largest], rtol=0, atol=1e-7)
            numeric = estimates
        rows.append(
            dict(
                dataset=name,
                program=src["program"],
                epsilon=src["epsilon"],
                rep=src["rep"],
                seconds=src["seconds"],
                score=score,
                projected_gradient=float(abs(projected).max()),
                largest_model_finite_differences=numeric,
                largest_coordinate=int(np.argmax(abs(projected))),
                largest_kind="branch"
                if int(np.argmax(abs(projected))) < len(groups)
                else "model",
                toytree_gradient_gate=1e-5,
                passes_gradient_gate=bool(abs(projected).max() <= 1e-5),
            )
        )
(base / "optimality.json").write_text(json.dumps(rows, indent=2) + "\n")
summary = []
for name in ("taxa30", "taxa100"):
    for program, epsilon in [
        ("toytree", None),
        ("phangorn", 1e-8),
        ("phangorn", 1e-10),
        ("phangorn", 1e-12),
    ]:
        subset = [
            x
            for x in rows
            if x["dataset"] == name
            and x["program"] == program
            and x["epsilon"] == epsilon
        ]
        summary.append(
            dict(
                dataset=name,
                program=program,
                epsilon=epsilon,
                seconds=statistics.median(x["seconds"] for x in subset),
                score=subset[0]["score"],
                projected_gradient=subset[0]["projected_gradient"],
                largest_kind=subset[0]["largest_kind"],
                passes_gradient_gate=subset[0]["passes_gradient_gate"],
            )
        )
(base / "optimality-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
