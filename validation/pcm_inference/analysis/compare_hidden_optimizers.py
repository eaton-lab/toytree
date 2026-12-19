"""Compare optimized objectives without asserting unique rates or superiority.

The six cases reuse the small hidden-model reference datasets. They match Q
constraints, joint root priors and rate bounds, but not restart distributions
or algorithms. This is an optimization diagnostic, not a recovery benchmark.
"""

import argparse
import hashlib
import json
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
import toytree  # noqa: E402
from validation.pcm_inference.run_validation import provenance, write_json  # noqa: E402

FIXTURES = ROOT / "validation/pcm_inference/fixtures"


def case_inputs(case):
    """Read matched data and observed-major joint root priors from fixtures."""
    cases = pd.read_csv(FIXTURES / "r_hidden_cases.csv").set_index("case")
    traits = pd.read_csv(FIXTURES / "r_hidden_traits.csv")
    rates = pd.read_csv(FIXTURES / "r_hidden_rates.csv")
    tree = toytree.tree(cases.loc[case, "newick"])
    values = traits[traits.case == case].set_index("tip").state.rename("X")
    prior = (
        rates[(rates.case == case) & (rates.to == 0)]
        .sort_values("from")
        .root_prior.to_numpy()
    )
    return tree, values, prior


def compound_q(first, second, hidden):
    """Build three tied direct rates explicitly in observed-major order."""
    q = np.array(
        [
            [0.0, hidden, first, 0.0],
            [hidden, 0.0, 0.0, second],
            [first, 0.0, 0.0, hidden],
            [0.0, second, hidden, 0.0],
        ]
    )
    np.fill_diagonal(q, -q.sum(axis=1))
    return q


def enumerated_hidden_likelihood(tree, observations, q, prior):
    """Sum complete assignments with two compatible hidden states at each tip."""
    transitions = {node.idx: expm(q * node.dist) for node in tree[:-1]}
    states = [
        [2 * int(observations[node.name]) + h for h in range(2)]
        if node.is_leaf()
        else range(4)
        for node in tree
    ]
    mass = 0.0
    for assignment in product(*states):
        probability = prior[assignment[-1]]
        for node in tree[:-1]:
            probability *= transitions[node.idx][
                assignment[node.up.idx], assignment[node.idx]
            ]
        mass += probability
    return float(np.log(mass))


def run():
    """Fit independently, reevaluate both solutions, and retain objective gaps."""
    rows = []
    references = pd.read_csv(FIXTURES / "r_hidden_optimized_cases.csv")
    for row in references.itertuples(index=False):
        tree, observations, prior = case_inputs(row.case)
        rq = compound_q(row.observed_H1, row.observed_H2, row.hidden_rate)
        r_recomputed = enumerated_hidden_likelihood(tree, observations, rq, prior)
        start = time.perf_counter()
        fit = tree.pcm.fit_discrete_hidden_ctmc(
            observations,
            2,
            model="ER",
            nhidden=2,
            hidden_model="SYM",
            root_prior=prior,
            nstarts=10,
            max_iter=1000,
            bounds_rates=(row.lower_bound, row.upper_bound),
            seed=row.seed,
        )
        seconds = time.perf_counter() - start
        py_recomputed = enumerated_hidden_likelihood(
            tree, observations, np.asarray(fit.qmatrix), prior
        )
        if abs(r_recomputed - row.log_likelihood) > 1e-9:
            raise ValueError("R optimized likelihood does not match enumeration")
        if abs(py_recomputed - fit.log_likelihood) > 1e-9:
            raise ValueError("ToyTree optimized likelihood does not match enumeration")
        rows.append(
            dict(
                case=row.case,
                nobs=tree.ntips,
                nparams=fit.nparams,
                bounds_rates=[row.lower_bound, row.upper_bound],
                seed=row.seed,
                r_log_likelihood=row.log_likelihood,
                toytree_log_likelihood=fit.log_likelihood,
                toytree_minus_r=fit.log_likelihood - row.log_likelihood,
                r_enumeration_error=r_recomputed - row.log_likelihood,
                toytree_enumeration_error=py_recomputed - fit.log_likelihood,
                r_qmatrix=rq.tolist(),
                toytree_qmatrix=np.asarray(fit.qmatrix).tolist(),
                toytree_converged=fit.converged,
                toytree_boundary=fit.boundary,
                r_converged=None,
                r_convergence_note="corHMM 2.8 discards per-restart nloptr status",
                r_seconds=row.seconds,
                toytree_seconds=seconds,
                toytree_starts=json.loads(
                    fit.optimizer_starts.to_json(orient="records")
                ),
            )
        )
    return dict(
        kind=(
            "small matched optimized-objective diagnostic; "
            "not a statistical or runtime benchmark"
        ),
        provenance=provenance(),
        analysis_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        fixture_sha256={
            name: hashlib.sha256((FIXTURES / name).read_bytes()).hexdigest()
            for name in [
                "r_hidden_cases.csv",
                "r_hidden_traits.csv",
                "r_hidden_rates.csv",
                "r_hidden_optimized_cases.csv",
                "r_hidden_optimized_versions.csv",
            ]
        },
        r_versions=pd.read_csv(FIXTURES / "r_hidden_optimized_versions.csv").to_dict(
            "records"
        ),
        r_generator_sha256=hashlib.sha256(
            (
                ROOT
                / "validation/pcm_inference/generate_r_hidden_optimized_references.R"
            ).read_bytes()
        ).hexdigest(),
        limitations=[
            "Six four-tip datasets; weak identification and bound solutions expected.",
            "Algorithms, start distributions and stopping rules differ.",
            "Objective agreement is not unique-rate or global-optimum proof.",
            "No recovery accuracy or fair runtime advantage is established.",
        ],
        cases=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    result = run()
    write_json(arguments.output, result)
    for case in result["cases"]:
        print(
            case["case"],
            "ToyTree - R loglik:",
            case["toytree_minus_r"],
            "ToyTree converged:",
            case["toytree_converged"],
        )
