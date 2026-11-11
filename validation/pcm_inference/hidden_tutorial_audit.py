"""Reproduce the hidden-rate tutorial search and optimizer sensitivity checks.

This is a selected teaching example, not a recovery/calibration study. Every
explored dataset is named below; unsuccessful candidates remain in the report.
Run from the repository with the toytree-dev environment, preferably setting
OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1 for these small matrix operations.
"""
import argparse
import json
from pathlib import Path
import time

import numpy as np
import toytree


CASES = {}
for group, kind, tips, height, tree_seed, rates, switch, seeds in [
    ("birth-death-128", "birth-death", 128, 5, 401, (.03, 1.), .08, range(402, 406)),
    ("balanced-128", "balanced", 128, 5, None, (.08, .8), .08, range(502, 506)),
    ("balanced-256", "balanced", 256, 4, None, (.1, 1.5), .1, range(602, 606)),
    ("contrast-256", "birth-death", 256, 10, 801, (.15, 3.), .05, range(802, 814)),
    ("birth-death-256", "birth-death", 256, 8, 701, (.08, 1.2), .06, range(702, 706)),
]:
    for seed in seeds:
        CASES[f"{group}-{seed}"] = dict(
            kind=kind, ntips=tips, height=height, tree_seed=tree_seed,
            observed_rates=rates, hidden_rate=switch, trait_seed=seed,
        )


def dataset(config):
    """Generate the tree and both components; the fit only receives tip traits."""
    if config["kind"] == "balanced":
        tree = toytree.rtree.baltree(config["ntips"], treeheight=config["height"])
    else:
        tree = toytree.rtree.birth_death_conditioned_tree(
            ntips=config["ntips"], crown_age=config["height"],
            birth_rate=1., death_rate=.1, seed=config["tree_seed"],
        )
    slow, fast = config["observed_rates"]
    switch = config["hidden_rate"]
    params = dict(
        observed_rates=np.array([[[0, slow], [slow, 0]], [[0, fast], [fast, 0]]]),
        hidden_rates=np.array([[0, switch], [switch, 0]]),
    )
    truth = tree.pcm.simulate_discrete_hidden_trait(
        2, params=params, state_labels=["absent", "present"],
        hidden_names=["H1", "H2"], root_prior=np.full(4, .25),
        name="habit", seed=config["trait_seed"],
    )
    return tree, truth


def evaluate(case, nstarts=10, optimizer_seed=406, bounds=None, time_scale=1.):
    """Compare matched roots and observations, retaining all restart objectives."""
    before = time.monotonic()
    config = CASES[case]
    tree, truth = dataset(config)
    for node in tree[:-1]:
        node._dist *= time_scale
    tree._update()
    observed = truth.habit.iloc[:tree.ntips].copy()
    fit = tree.pcm.fit_discrete_hidden_ctmc(
        observed, 2, root_prior=np.full(4, .25), nstarts=nstarts,
        bounds_rates=bounds, seed=optimizer_seed,
    )
    hidden = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(observed, 2, model_fit=fit)
    ordinary = tree.pcm.infer_ancestral_states_discrete_ctmc(
        observed, 2, "ER", state_labels=["absent", "present"], root_prior=[.5, .5],
    )
    er_fit = ordinary["model_fit"]
    targets = (truth.habit.iloc[tree.ntips:] == "present").to_numpy(float)
    hp = np.array(hidden["data"].habit_anc_posterior.tolist())[tree.ntips:, 1]
    ep = np.array(ordinary["data"].habit_anc_posterior.tolist())[tree.ntips:, 1]
    rates = fit.simulation_params["observed_rates"][:, 0, 1]
    # Align by rate for this binary ER illustration, never by posterior truth.
    fast_index = int(rates.argmax())
    fast_probs = np.array(hidden["data"].habit_hidden_posterior.tolist())[tree.ntips:, fast_index]
    fast_truth = (truth.habit_hidden.iloc[tree.ntips:] == "H2").to_numpy(float)
    return dict(
        case=case, configuration=config, optimizer_seed=optimizer_seed,
        nstarts=nstarts, time_scale=time_scale, bounds=fit.bounds_rates,
        seconds=time.monotonic() - before, converged=fit.converged,
        boundary=fit.boundary, log_likelihood=fit.log_likelihood,
        ordinary_log_likelihood=er_fit.log_likelihood,
        delta_aic_er_minus_hidden=(2 - 2 * er_fit.log_likelihood) - (6 - 2 * fit.log_likelihood),
        observed_rates=rates.tolist(), hidden_switch=float(fit.simulation_params["hidden_rates"][0, 1]),
        hidden_brier=float(np.mean((hp - targets) ** 2)),
        er_brier=float(np.mean((ep - targets) ** 2)),
        hidden_error=float(np.mean((hp > .5) != targets)),
        er_error=float(np.mean((ep > .5) != targets)),
        regime_brier=float(np.mean((fast_probs - fast_truth) ** 2)),
        root_observed=hidden["data"].habit_anc_posterior.iloc[-1],
        root_hidden=hidden["data"].habit_hidden_posterior.iloc[-1],
        qmatrix=fit.qmatrix.tolist(),
        starts=fit.optimizer_starts.to_dict(orient="records"),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=list(CASES), action="append")
    parser.add_argument("--nstarts", type=int, default=10)
    parser.add_argument("--optimizer-seed", type=int, default=406)
    parser.add_argument("--rate-bounds", type=float, nargs=2)
    parser.add_argument("--time-scale", type=float, default=1.)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for case in args.case or CASES:
        row = evaluate(case, args.nstarts, args.optimizer_seed, args.rate_bounds, args.time_scale)
        rows.append(row)
        args.output.write_text(json.dumps(rows, indent=2) + "\n")
        print(case, row["delta_aic_er_minus_hidden"], row["hidden_brier"], row["boundary"], flush=True)


if __name__ == "__main__":
    main()
