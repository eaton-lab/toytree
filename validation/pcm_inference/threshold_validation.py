"""Independent threshold generation, coarse SBC and saved-posterior scoring."""

import hashlib
import os
from pathlib import Path

import numpy as np
import pandas as pd

SAMPLING = {
    "quick": dict(nchains=4, nsteps=4000, burnin=1000, thin=2),
    "confirmation": dict(nchains=4, nsteps=10000, burnin=2000, thin=4),
}
SCENARIOS = (
    "binary_sbc",
    "ordered_sbc",
    "ordered_rare",
    "ordered_absent",
    "prior_sensitivity",
    "missing_zero_sbc",
)


def generate_threshold_case(tree, units, scenario, rng):
    """Generate edge innovations without calling ToyTree simulation/model helpers.

    SBC scenarios draw root/log gaps from the fitted priors. Rare/absent and
    prior-sensitivity cases use fixed generating parameters, and are explicitly
    excluded from the uniform-rank interpretation. Branch-unit transformations
    preserve the categorical experiment at unit diffusion.
    """
    if scenario not in SCENARIOS:
        raise ValueError(f"Unknown threshold scenario: {scenario}")
    tree = tree.copy()
    if scenario == "missing_zero_sbc":
        tree[0]._dist = 0.0
        if tree.ntips > 3:
            tree[2]._dist = 0.0
        tree._update()
    scale = np.sqrt(units)
    nstates = 2 if scenario == "binary_sbc" else 3
    priors = dict(
        root_mean=0.0,
        root_sd=2 * scale,
        log_gap_mean=0.5 * np.log(units),
        log_gap_sd=1.0,
    )
    sbc = scenario.endswith("_sbc")
    if sbc:
        root = rng.normal(0.0, 2.0) * scale
        cuts = [0.0] if nstates == 2 else [0.0, np.exp(rng.normal()) * scale]
    else:
        root = 0.3 * scale
        gap = {"ordered_rare": 2.5, "ordered_absent": 8.0, "prior_sensitivity": 1.5}[
            scenario
        ]
        cuts = [0.0, gap * scale]
    liabilities = np.empty(tree.nnodes)
    liabilities[-1] = root
    for node in tree.traverse("preorder"):
        if node.up is not None:
            liabilities[node.idx] = liabilities[node.up.idx] + rng.normal() * np.sqrt(
                node.dist
            )
    # Explicit interval comparisons provide a separate categorization path.
    states = np.zeros(tree.nnodes, dtype=int)
    for cut in cuts:
        states += liabilities >= cut
    observed = np.full(tree.nnodes, np.nan)
    observed[: tree.ntips] = states[: tree.ntips]
    if scenario == "missing_zero_sbc":
        observed[1 : tree.ntips : 2] = np.nan
        if tree.nnodes > tree.ntips + 1:
            observed[tree.ntips] = states[tree.ntips]
    labels = ("low", "high") if nstates == 2 else ("low", "middle", "high")
    data = pd.Series(
        [np.nan if np.isnan(s) else labels[int(s)] for s in observed], name="X"
    )
    alternate = dict(
        root_mean=0.0,
        root_sd=0.7 * scale,
        log_gap_mean=np.log(2.0 * scale),
        log_gap_sd=0.4,
    )
    return dict(
        tree=tree,
        liabilities=liabilities,
        states=states,
        observed=observed,
        data=data,
        cuts=np.array(cuts),
        root=root,
        labels=labels,
        priors=priors,
        alternate_priors=alternate,
        sbc=sbc,
    )


def summarize_posterior(fit, case, units, calibration_rng):
    """Retain failures, intervals and independent-chain SBC ranks in a small record."""
    from toytree.pcm.src.traits._threshold_diagnostics import chain_diagnostics

    tree = case["tree"]
    output = dict(
        complete=fit.complete,
        converged=fit.converged,
        message=fit.sampler_message,
        priors=fit.priors,
        prior_version=fit.prior_version,
        chain_seeds=fit.chain_seeds,
        chain_diagnostics=fit.chain_diagnostics.to_dict("records"),
        parameter_summary=fit.parameter_summary.to_dict("index"),
        data_fingerprint=fit.data_fingerprint,
        ancestral=[],
        sbc_ranks={},
        estimates={},
        truth={},
    )
    diagnostic = fit.diagnostics[~fit.diagnostics.fixed]
    finite = diagnostic.rhat[np.isfinite(diagnostic.rhat)]
    output["mixing"] = dict(
        checked_quantities=len(diagnostic),
        undefined_rhat=int((~np.isfinite(diagnostic.rhat)).sum()),
        max_rhat=float(finite.max()) if len(finite) else None,
        min_bulk_ess=float(diagnostic.ess_bulk.min()),
        min_tail_ess=float(diagnostic.ess_tail.min()),
        failed_quantities=int((diagnostic.status != "passed").sum()),
    )
    if not fit.complete:
        return output
    scale = np.sqrt(units)
    output["estimates"]["root"] = fit.summary.loc["root_liability", "mean"] / scale
    output["truth"]["root"] = case["root"] / scale
    if len(case["cuts"]) > 1:
        output["estimates"]["gap"] = fit.summary.loc["threshold[1]", "mean"] / scale
        output["truth"]["gap"] = case["cuts"][1] / scale
    summary = fit.liability_summary
    groups = fit.group_liability_draws
    cuts = fit.threshold_draws
    for node in range(tree.ntips, tree.nnodes):
        liability = groups[:, :, fit.node_groups[node]]
        categories = np.sum(liability[:, :, None] >= cuts, axis=2)
        probabilities = [(categories == i).mean() for i in range(len(case["labels"]))]
        row = summary.loc[node]
        group = fit.node_groups[node]
        fixed_category = np.isfinite(case["observed"][fit.node_groups == group]).any()
        probability_mcse = [
            0.0
            if fixed_category
            else chain_diagnostics((categories == i).astype(float))["mcse_mean"]
            for i in range(len(case["labels"]))
        ]
        output["ancestral"].append(
            dict(
                node=node,
                is_root=node == tree.nnodes - 1,
                known_category=bool(np.isfinite(case["observed"][node])),
                truth_liability=case["liabilities"][node] / scale,
                mean=row["mean"] / scale,
                lower=row["lower"] / scale,
                upper=row["upper"] / scale,
                truth_state=int(case["states"][node]),
                probabilities=probabilities,
                probability_mcse=probability_mcse,
                rhat=row.rhat,
                ess_bulk=row.ess_bulk,
                ess_tail=row.ess_tail,
                mean_mcse=row.mcse_mean / scale,
            )
        )
    # One randomly selected retained draw per independent chain gives four
    # conditionally independent candidates, avoiding false independence of
    # successive MCMC draws. This deliberately gives coarse ranks 0..4.
    if case["sbc"]:
        indices = calibration_rng.integers(groups.shape[1], size=groups.shape[0])
        output["sbc_draw_indices"] = indices.tolist()
        chain = np.arange(groups.shape[0])
        quantities = {"root": (groups[chain, indices, fit.root_group], case["root"])}
        if len(case["cuts"]) > 1:
            quantities["log_gap"] = (
                np.log(cuts[chain, indices, 1]),
                np.log(case["cuts"][1]),
            )
        if tree.nnodes > tree.ntips + 1:
            node = tree.ntips  # chosen before inspecting recovery
            quantities["first_internal_liability"] = (
                groups[chain, indices, fit.node_groups[node]],
                case["liabilities"][node],
            )
        for name, (draws, truth) in quantities.items():
            rank = int(np.sum(draws < truth))
            tied = int(np.sum(draws == truth))
            if tied:
                rank += int(calibration_rng.integers(tied + 1))
            output["sbc_ranks"][name] = dict(
                rank=rank, nposterior=len(draws), ties=tied
            )
    return output


def threshold_task(tree, units, scenario, rng, fit_seed, task):
    """Fit one prespecified dataset, preserving full draws and compact summaries."""
    from toytree.pcm import fit_discrete_threshold_mcmc

    case = generate_threshold_case(tree, units, scenario, rng)
    controls = task.get("threshold_sampling", SAMPLING["quick"])
    seeds = (
        np.random.SeedSequence(fit_seed)
        if not isinstance(fit_seed, np.random.SeedSequence)
        else fit_seed
    )
    primary_seed, alternate_seed, calibration_seed = seeds.spawn(3)
    calibration_rng = np.random.default_rng(calibration_seed)
    fit = fit_discrete_threshold_mcmc(
        case["tree"],
        case["data"],
        len(case["labels"]),
        state_labels=case["labels"],
        priors=case["priors"],
        seed=primary_seed,
        **controls,
    )
    primary = summarize_posterior(fit, case, units, calibration_rng)
    result = dict(
        converged=fit.converged,
        boundary=False,
        complete=fit.complete,
        message=fit.sampler_message,
        estimates=primary["estimates"],
        truth=primary["truth"],
        standard_errors={},
        posterior=primary,
        sampling=controls,
        sbc=case["sbc"],
        newick=case["tree"].write(None, dist_formatter="%.17g"),
        state_labels=case["labels"],
        branch_units=units,
        nmissing_tips=int(np.isnan(case["observed"][: tree.ntips]).sum()),
        tip_counts=np.bincount(
            case["states"][: tree.ntips], minlength=len(case["labels"])
        ).tolist(),
        observation_counts=[
            int(np.sum(case["observed"] == i)) for i in range(len(case["labels"]))
        ],
        truth_root=case["root"],
        truth_cuts=case["cuts"].tolist(),
    )
    arrays = dict(
        group_liabilities=fit.group_liability_draws,
        thresholds=fit.threshold_draws,
        node_groups=fit.node_groups,
        sample_steps=fit.sample_steps,
        truth_liabilities=case["liabilities"],
        truth_states=case["states"],
        observed=case["observed"],
    )
    if scenario == "prior_sensitivity":
        alternate = fit_discrete_threshold_mcmc(
            case["tree"],
            case["data"],
            len(case["labels"]),
            state_labels=case["labels"],
            priors=case["alternate_priors"],
            seed=alternate_seed,
            **controls,
        )
        result["alternate_posterior"] = summarize_posterior(
            alternate, case, units, calibration_rng
        )
        result["converged"] = fit.converged and alternate.converged
        result["complete"] = fit.complete and alternate.complete
        arrays["alternate_group_liabilities"] = alternate.group_liability_draws
        arrays["alternate_thresholds"] = alternate.threshold_draws
    if not result["complete"]:
        result["error"] = (
            "One or more threshold chains failed; partial draws and records retained."
        )
    # Keep numerical posterior draws untracked. Atomic publication prevents a
    # completed JSON task from pointing to a half-written archive.
    archive = Path(task["path"]).with_suffix(".draws.npz")
    archive.parent.mkdir(parents=True, exist_ok=True)
    temporary = archive.with_suffix(f".{os.getpid()}.tmp")
    with temporary.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
    temporary.replace(archive)
    result["draw_archive"] = dict(
        path=str(archive),
        sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
        bytes=archive.stat().st_size,
    )
    return result


def score_threshold(records):
    """Score saved summaries only; retain poor mixing and cluster by dataset."""
    from scipy.stats import binomtest

    def binomial(count, total):
        if not total:
            return dict(n=0, count=count, fraction=None, interval_95=None)
        ci = binomtest(count, total).proportion_ci()
        return dict(
            n=total, count=count, fraction=count / total, interval_95=[ci.low, ci.high]
        )

    complete = [r for r in records if r.get("complete")]
    result = dict(
        n_tasks=len(records),
        complete_fraction=len(complete) / len(records) if records else None,
        n_complete=len(complete),
        n_mixing_passed=sum(r.get("converged", False) for r in records),
        tip_category_absence={
            str(i): binomial(
                sum(r["tip_counts"][i] == 0 for r in complete), len(complete)
            )
            for i in range(max([len(r["tip_counts"]) for r in complete], default=0))
        },
        recovery={},
        sbc={},
        prior_sensitivity=[],
        interpretation=(
            "Empirical recovery and coarse SBC; "
            "complete poorly mixed fits remain included."
        ),
    )
    for name, subset in [
        ("all_complete", complete),
        ("mixing_passed", [r for r in complete if r["converged"]]),
    ]:
        entry = {"parameter_coverage": {}}
        for parameter, quantity in [
            ("root", "root_liability"),
            ("gap", "threshold[1]"),
        ]:
            available = [r for r in subset if parameter in r["truth"]]
            covered = 0
            for record in available:
                interval = record["posterior"]["parameter_summary"][quantity]
                scale = np.sqrt(record["branch_units"])
                covered += (
                    interval["lower"] / scale
                    <= record["truth"][parameter]
                    <= interval["upper"] / scale
                )
            entry["parameter_coverage"][parameter] = binomial(
                int(covered), len(available)
            )
        for region in ["root", "nonroot"]:
            summaries = []
            for record in subset:
                rows = [
                    v
                    for v in record["posterior"]["ancestral"]
                    if v["is_root"] == (region == "root")
                ]
                if not rows:
                    continue
                coverage = np.mean(
                    [v["lower"] <= v["truth_liability"] <= v["upper"] for v in rows]
                )
                brier = np.mean(
                    [
                        sum(
                            (p - (i == v["truth_state"])) ** 2
                            for i, p in enumerate(v["probabilities"])
                        )
                        for v in rows
                    ]
                )
                accuracy = np.mean(
                    [np.argmax(v["probabilities"]) == v["truth_state"] for v in rows]
                )
                summaries.append((coverage, brier, accuracy))
            entry[region] = dict(
                n_datasets=len(summaries),
                mean_liability_95_coverage=None,
                mean_brier=None,
                mean_category_accuracy=None,
            )
            if summaries:
                entry[region].update(
                    zip(
                        (
                            "mean_liability_95_coverage",
                            "mean_brier",
                            "mean_category_accuracy",
                        ),
                        np.mean(summaries, axis=0).tolist(),
                    )
                )
        result["recovery"][name] = entry
        sbc = {}
        quantities = sorted({q for r in subset for q in r["posterior"]["sbc_ranks"]})
        for quantity in quantities:
            ranks = [
                r["posterior"]["sbc_ranks"][quantity]
                for r in subset
                if quantity in r["posterior"]["sbc_ranks"]
            ]
            nposterior = ranks[0]["nposterior"]
            counts = np.bincount([r["rank"] for r in ranks], minlength=nposterior + 1)
            sbc[quantity] = dict(
                n_datasets=len(ranks),
                nposterior=nposterior,
                rank_counts=counts.tolist(),
                expected_fraction=1 / (nposterior + 1),
                rank_intervals_95=[
                    binomial(int(c), len(ranks))["interval_95"] for c in counts
                ],
                tied_datasets=sum(r["ties"] > 0 for r in ranks),
            )
        result["sbc"][name] = sbc
    for record in complete:
        alternate = record.get("alternate_posterior")
        if alternate is None or not alternate["complete"]:
            continue
        main = {v["node"]: v for v in record["posterior"]["ancestral"]}
        distances = [
            np.abs(
                np.array(v["probabilities"]) - main[v["node"]]["probabilities"]
            ).sum()
            / 2
            for v in alternate["ancestral"]
        ]
        result["prior_sensitivity"].append(
            dict(
                task=record["task"]["id"],
                both_mixing_passed=record["converged"],
                root_mean_shift=alternate["estimates"]["root"]
                - record["posterior"]["estimates"]["root"],
                gap_mean_shift=alternate["estimates"]["gap"]
                - record["posterior"]["estimates"]["gap"],
                mean_category_total_variation=float(np.mean(distances)),
            )
        )
    return result
