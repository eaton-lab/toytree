#!/usr/bin/env python
"""Independent public hidden-state CTMC simulation validation.

Compound generators are assembled directly from their biological definition.
Transition laws use a Poisson/uniformization series, independently of the
production matrix-exponential kernel. Enumerating complete small-tree node
assignments checks both components, their dependence, and observed projections.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom, poisson

import toytree

BASE_SEED = 20260921
FAMILY_ERROR = 1e-6
REFERENCE_ERROR = 1e-11
TREE = "((a:0.2,b:0.7)ancestor:0.35,c:1.1)root;"
CASES = {
    "er_switching": dict(
        newick=TREE,
        model="ER",
        hidden_model="ER",
        observed=[[[0, 0.12], [0.12, 0]], [[0, 1.3], [1.3, 0]]],
        hidden=[[0, 0.2], [0.2, 0]],
        prior=[0.5, 0.1, 0.2, 0.2],
    ),
    "sym_three_observed": dict(
        newick="(a:0.1,b:0.4,c:1.3)root;",
        model="SYM",
        hidden_model="SYM",
        observed=[
            [[0, 0.1, 0.3], [0.1, 0, 0.5], [0.3, 0.5, 0]],
            [[0, 0.6, 0.2], [0.6, 0, 0.9], [0.2, 0.9, 0]],
        ],
        hidden=[[0, 0.3], [0.3, 0]],
        prior=[0.1, 0.2, 0.15, 0.2, 0.25, 0.1],
    ),
    "ard_directional": dict(
        newick=TREE,
        model="ARD",
        hidden_model="ARD",
        observed=[[[0, 0.2], [0.4, 0]], [[0, 1.2], [0.7, 0]]],
        hidden=[[0, 0.3], [0.1, 0]],
        prior=[0.05, 0.15, 0.3, 0.5],
    ),
    "one_hidden_stationary": dict(
        newick=TREE,
        model="ARD",
        hidden_model="ER",
        observed=[[[0, 0.4], [1.1, 0]]],
        hidden=[[0]],
        prior="stationary",
    ),
    "equal_observed_rates": dict(
        newick=TREE,
        model="ARD",
        hidden_model="ARD",
        observed=[[[0, 0.6], [0.3, 0]], [[0, 0.6], [0.3, 0]]],
        hidden=[[0, 0.7], [0.2, 0]],
        prior=[0.14, 0.56, 0.06, 0.24],
    ),
    "zero_and_saturated_edges": dict(
        newick="(a:0,b:0.0001,c:100)root;",
        model="ER",
        hidden_model="SYM",
        observed=[[[0, 0.2], [0.2, 0]], [[0, 1.1], [1.1, 0]]],
        hidden=[[0, 0.3], [0.3, 0]],
        prior=None,
    ),
    "reducible_irreversible": dict(
        newick=TREE,
        model="ARD",
        hidden_model="ARD",
        observed=[[[0, 0.8], [0, 0]], [[0, 0.1], [0, 0]]],
        hidden=[[0, 0.2], [0, 0]],
        prior=[1, 0, 0, 0],
    ),
    "sym_three_hidden": dict(
        newick="(a:0.3,b:1.2)root;",
        model="ER",
        hidden_model="SYM",
        observed=[[[0, 0.2], [0.2, 0]], [[0, 0.7], [0.7, 0]], [[0, 1.3], [1.3, 0]]],
        hidden=[[0, 0.1, 0.3], [0.1, 0, 0.5], [0.3, 0.5, 0]],
        prior=None,
    ),
}
REPO = Path(__file__).resolve().parents[2]
SOURCE_PATHS = [Path(__file__)] + [
    REPO / path
    for path in [
        "toytree/pcm/src/simulation/sim_discrete_hidden.py",
        "toytree/pcm/src/_shared/validation.py",
        "toytree/pcm/src/_shared/_inference_utils.py",
        "toytree/pcm/src/discrete/fit_discrete_hidden_ctmc.py",
        "toytree/pcm/src/discrete/_ctmc_fit.py",
    ]
]


def generator(case):
    """Assemble Q using observed-major compound indices, independently."""
    observed, hidden = np.asarray(case["observed"]), np.asarray(case["hidden"])
    nhidden, nstates, _ = observed.shape
    qmatrix = np.zeros((nstates * nhidden, nstates * nhidden))
    for state in range(nstates):
        for regime in range(nhidden):
            source = state * nhidden + regime
            for other_state in range(nstates):
                if other_state != state:
                    qmatrix[source, other_state * nhidden + regime] = observed[
                        regime, state, other_state
                    ]
            for other_regime in range(nhidden):
                if other_regime != regime:
                    qmatrix[source, state * nhidden + other_regime] = hidden[
                        regime, other_regime
                    ]
            qmatrix[source, source] = -qmatrix[source].sum()
    return qmatrix


def uniformization(qmatrix, duration):
    """Evaluate a bounded Poisson series, splitting long time intervals.

    For omega >= max(-Qii), B=I+Q/omega is stochastic and
    P(t)=sum Poisson(k; omega*t) B**k. Keeping interval means below eight
    avoids underflow. Omitted Poisson mass is below 1e-16 per interval;
    the final validation probability allowance also covers roundoff.
    """
    omega = float(max(-np.diag(qmatrix)))
    identity = np.eye(len(qmatrix))
    if duration == 0 or omega == 0:
        return identity
    pieces = max(1, int(np.ceil(omega * duration / 8)))
    mean = omega * duration / pieces
    jump = identity + qmatrix / omega
    power = identity.copy()
    weight = np.exp(-mean)
    transition = weight * power
    k = 0
    while poisson.sf(k, mean) > 1e-16:
        k += 1
        weight *= mean / k
        power = power @ jump
        transition += weight * power
    return np.linalg.matrix_power(transition, pieces)


def root_probabilities(case):
    """Resolve the specified root independently; stationary case is binary."""
    qmatrix = generator(case)
    if case["prior"] is None:
        return np.full(len(qmatrix), 1 / len(qmatrix))
    if isinstance(case["prior"], str):
        # One hidden regime, observed binary rates a->b=.4 and b->a=1.1.
        forward, backward = case["observed"][0][0][1], case["observed"][0][1][0]
        return np.array([backward, forward]) / (forward + backward)
    return np.asarray(case["prior"], dtype=float)


def enumerate_distribution(name):
    """Enumerate all complete node assignments and their tree probabilities."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    qmatrix = generator(case)
    states = np.array(list(itertools.product(range(len(qmatrix)), repeat=tree.nnodes)))
    probabilities = root_probabilities(case)[states[:, tree.treenode.idx]].copy()
    for child in tree:
        if child.up is not None:
            transition = uniformization(qmatrix, child.dist)
            probabilities *= transition[states[:, child.up.idx], states[:, child.idx]]
    if abs(probabilities.sum() - 1) > REFERENCE_ERROR:
        raise AssertionError("Independent probability mass does not sum to one")
    return states, probabilities


def sample_case(name, nreplicates=3000, seed=BASE_SEED):
    """Sample public labeled observed/hidden states and check returned metadata."""
    case = CASES[name]
    observed = np.asarray(case["observed"])
    nhidden, nstates, _ = observed.shape
    state_labels = ["zebra", "ant", "moose"][:nstates]
    hidden_names = ["slow", "rapid", "middle"][:nhidden]
    lookup = {
        (state, regime): i * nhidden + j
        for i, state in enumerate(state_labels)
        for j, regime in enumerate(hidden_names)
    }
    tree = toytree.tree(case["newick"])
    rng = np.random.default_rng(seed)
    samples = np.empty((nreplicates, tree.nnodes), dtype=int)
    for idx in range(nreplicates):
        frame = tree.pcm.simulate_discrete_hidden_trait(
            nstates=nstates,
            model=case["model"],
            nhidden=nhidden,
            hidden_model=case["hidden_model"],
            params={"observed_rates": case["observed"], "hidden_rates": case["hidden"]},
            root_prior=case["prior"],
            state_labels=state_labels,
            hidden_names=hidden_names,
            name="character",
            seed=rng,
        )
        if list(frame.index) != list(range(tree.nnodes)):
            raise AssertionError("Result must preserve node indices")
        if idx == 0:
            np.testing.assert_allclose(
                frame.attrs["qmatrix"], generator(case), atol=1e-14, rtol=0
            )
            np.testing.assert_allclose(
                frame.attrs["root_prior"], root_probabilities(case), atol=1e-13, rtol=0
            )
            if list(frame.attrs["compound_states"]) != list(lookup):
                raise AssertionError("Compound state metadata lost declared ordering")
            for key, expected in [
                ("observed_rates", observed),
                ("hidden_rates", np.asarray(case["hidden"])),
            ]:
                np.testing.assert_allclose(
                    frame.attrs["simulation_params"][key], expected, atol=1e-14, rtol=0
                )
        samples[idx] = [
            lookup[pair] for pair in frame.itertuples(index=False, name=None)
        ]
    return samples


def score_case(name, samples):
    """Check joint, node, and node-pair distributions in all projections."""
    case = CASES[name]
    nhidden, nstates, _ = np.asarray(case["observed"]).shape
    tree = toytree.tree(case["newick"])
    samples = np.asarray(samples)
    reference, mass = enumerate_distribution(name)
    groups = (
        [tuple(range(tree.nnodes))]
        + [(idx,) for idx in range(tree.nnodes)]
        + list(itertools.combinations(range(tree.nnodes), 2))
    )
    projections = [
        ("joint", samples, reference, nstates * nhidden),
        ("observed", samples // nhidden, reference // nhidden, nstates),
        ("hidden", samples % nhidden, reference % nhidden, nhidden),
    ]
    total = sum(base ** len(group) for _, _, _, base in projections for group in groups)
    tail = FAMILY_ERROR / (2 * len(CASES) * total)
    summaries = []
    for label, projected, states, base in projections:
        for group in groups:
            powers = base ** np.arange(len(group) - 1, -1, -1)
            size = base ** len(group)
            probabilities = np.bincount(
                states[:, group] @ powers, weights=mass, minlength=size
            )
            counts = np.bincount(projected[:, group] @ powers, minlength=size)
            # Summation and uniformization have a bounded absolute tolerance.
            lower_prob = np.maximum(0, probabilities - REFERENCE_ERROR)
            upper_prob = np.minimum(1, probabilities + REFERENCE_ERROR)
            lower = binom.ppf(tail, len(samples), lower_prob)
            upper = binom.isf(tail, len(samples), upper_prob)
            # Structural zeros remain impossible; numerical error must never
            # turn an unreachable configuration into an admissible observation.
            upper[probabilities == 0] = 0
            failures = np.flatnonzero((counts < lower) | (counts > upper))
            summaries.append(
                dict(
                    projection=label,
                    nodes=list(group),
                    cells=size,
                    max_absolute_frequency_error=float(
                        np.max(abs(counts / len(samples) - probabilities))
                    ),
                    passed=len(failures) == 0,
                    failures=[
                        dict(
                            cell=int(idx),
                            count=int(counts[idx]),
                            probability=float(probabilities[idx]),
                            lower=float(lower[idx]),
                            upper=float(upper[idx]),
                        )
                        for idx in failures
                    ],
                )
            )
    return dict(
        case=name,
        configuration=case,
        nreplicates=len(samples),
        total_statistical_checks=total,
        per_check_tail_probability=tail,
        reference_probability_error=REFERENCE_ERROR,
        checks=summaries,
        passed=all(item["passed"] for item in summaries),
    )


def check_case(name, nreplicates=3000, seed=BASE_SEED):
    """Combine public sampling and independent scoring."""
    return score_case(name, sample_case(name, nreplicates, seed))


def main():
    """Write standalone evidence; shared runner also supports cached sampling."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nreplicates", type=int, default=20_000)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("results-hidden-analytic.json"),
    )
    args = parser.parse_args()
    results = [
        check_case(name, args.nreplicates, int(stream.generate_state(1)[0]))
        for name, stream in zip(
            CASES, np.random.SeedSequence(BASE_SEED).spawn(len(CASES))
        )
    ]
    record = dict(
        study="Independent hidden-state simulation validation",
        base_seed=BASE_SEED,
        family_error_probability_bound=FAMILY_ERROR,
        source_sha256={
            str(path.relative_to(REPO)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in SOURCE_PATHS
        },
        results=results,
        passed=all(result["passed"] for result in results),
    )
    args.output.write_text(json.dumps(record, indent=2) + "\n")
    if not record["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
