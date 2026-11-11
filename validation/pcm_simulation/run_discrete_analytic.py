#!/usr/bin/env python
"""Check public discrete simulation against independent closed-form CTMC laws.

No simulator/fitter transition kernel, matrix exponential, or stochastic-map
routine supplies the reference probabilities. Small-tree state configurations
are enumerated using scalar exponential formulas and the tree factorization
Pr(states) = root_prior[root] * product(P_edge[parent, child]).
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import platform
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.stats import binom

import toytree

BASE_SEED = 20260914
FAMILY_ERROR = 1e-6
LABELS = ("zebra", "ant", "moose")  # Intentionally not alphabetical.
CASES = {
    "er_tree": {
        "newick": "((a:0.2,b:0.7):0.35,c:1.1);",
        "model": "ER",
        "law": "er3",
        "relative_rates": 0.5,
        "rate_scalar": 0.8,
        "root_prior": [0.5, 0.3, 0.2],
    },
    "er_polytomy": {
        "newick": "(zero:0,short:0.001,medium:0.7,long:12);",
        "model": "ER",
        "law": "er3",
        "relative_rates": 0.5,
        "rate_scalar": 0.8,
        "root_prior": [0.2, 0.5, 0.3],
    },
    "sym_tree": {
        "newick": "((a:0.2,b:0.7):0.35,c:1.1);",
        "model": "SYM",
        "law": "sym3",
        "relative_rates": [[0, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0]],
        "rate_scalar": 1.2,
        "root_prior": [0.6, 0.25, 0.15],
    },
    "ard_tree": {
        "newick": "((a:0.2,b:0.7):0.35,c:1.1);",
        "model": "ARD",
        "law": "ard2",
        "relative_rates": [[0, 2], [0.5, 0]],
        "rate_scalar": 0.7,
        "root_prior": [0.7, 0.3],
    },
    "irreversible_tree": {
        "newick": "((a:0,b:0.7):0.35,c:2.1);",
        "model": "ARD",
        "law": "irreversible3",
        "relative_rates": [[0, 0.8, 0], [0, 0, 0.3], [0, 0, 0]],
        "rate_scalar": 1.7,
        "root_prior": [0.6, 0.3, 0.1],
    },
}


def transition_law(case: dict, duration: float) -> np.ndarray:
    """Evaluate a closed-form law without calling the production CTMC code."""
    t = duration * case["rate_scalar"]
    law = case["law"]
    if law == "er3":
        # Q = r(J - 3I): its constant and contrast eigenvalues are 0 and -3r.
        decay = np.exp(-3 * case["relative_rates"] * t)
        return np.eye(3) * decay + np.ones((3, 3)) * (
            -np.expm1(-3 * case["relative_rates"] * t) / 3
        )
    if law == "sym3":
        # A <-> B <-> C, both exchange rates r. Fixed orthogonal eigenvectors
        # give the solution for eigenvalues 0, -r, -3r without an eigensolver.
        rate = case["relative_rates"][0][1]
        contrast1 = np.array([1.0, 0.0, -1.0])
        contrast2 = np.array([1.0, -2.0, 1.0])
        return (
            np.ones((3, 3)) / 3
            + np.exp(-rate * t) * np.outer(contrast1, contrast1) / 2
            + np.exp(-3 * rate * t) * np.outer(contrast2, contrast2) / 6
        )
    if law == "ard2":
        # Two-state Kolmogorov solution, including unequal stationary weights.
        forward, backward = case["relative_rates"][0][1], case["relative_rates"][1][0]
        moved = -np.expm1(-(forward + backward) * t)
        p01 = forward * moved / (forward + backward)
        p10 = backward * moved / (forward + backward)
        return np.array([[1 - p01, p01], [p10, 1 - p10]])
    if law == "irreversible3":
        # A -> B -> C: integrate the density of the first jump and the chance
        # of remaining in B afterwards. C is absorbing; reversals are impossible.
        first, second = case["relative_rates"][0][1], case["relative_rates"][1][2]
        p00, p11 = np.exp(-first * t), np.exp(-second * t)
        p01 = first * (p00 - p11) / (second - first)
        return np.array([[p00, p01, 1 - p00 - p01], [0, p11, 1 - p11], [0, 0, 1]])
    raise ValueError(f"Unknown analytic law: {law}")


def enumerate_distribution(tree, case: dict) -> tuple[np.ndarray, np.ndarray]:
    """Return all node-state configurations and their exact tree probabilities."""
    nstates = len(case["root_prior"])
    states = np.array(list(itertools.product(range(nstates), repeat=tree.nnodes)))
    probabilities = np.asarray(case["root_prior"])[states[:, tree.treenode.idx]].copy()
    for child in tree:
        if child.up is not None:
            transition = transition_law(case, child.dist)
            probabilities *= transition[states[:, child.up.idx], states[:, child.idx]]
    np.testing.assert_allclose(probabilities.sum(), 1.0, atol=1e-13, rtol=0)
    if np.any(probabilities < -1e-14):
        raise AssertionError("Analytic reference contains a negative probability")
    return states, np.maximum(probabilities, 0)


def check_case(name: str, nreplicates: int = 4000, seed: int = BASE_SEED) -> dict:
    """Check joint, single-node, and node-pair frequencies from public calls.

    Each multinomial cell has a binomial marginal. Exact binomial quantiles,
    Bonferroni-corrected over all cells and all five scenarios, bound the chance
    of any Monte Carlo gate failing under the correct model by FAMILY_ERROR.
    Dependence between cells/checks does not invalidate this union bound.
    """
    start = time.perf_counter()
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    nstates = len(case["root_prior"])
    labels = LABELS[:nstates]
    label_index = {label: idx for idx, label in enumerate(labels)}
    states, expected = enumerate_distribution(tree, case)

    # A dedicated Generator advances across full, independent character draws.
    # Rates are supplied explicitly, so rate-generation noise is not confounded
    # with the sampling distribution being tested here.
    rng = np.random.default_rng(seed)
    samples = np.empty((nreplicates, tree.nnodes), dtype=int)
    for replicate in range(nreplicates):
        data = tree.pcm.simulate_discrete_trait(
            nstates=nstates,
            model=case["model"],
            relative_rates=case["relative_rates"],
            rate_scalar=case["rate_scalar"],
            root_prior=case["root_prior"],
            state_labels=labels,
            seed=rng,
        )
        if list(data.index) != list(range(tree.nnodes)):
            raise AssertionError("Public result did not preserve numeric node indices")
        samples[replicate] = [label_index[value] for value in data]

    # Joint configurations check the full traversal; aggregated node/pair checks
    # give greater sensitivity to root, branch, and shared-ancestry errors that
    # could otherwise be diluted among many low-probability configurations.
    groups = [tuple(range(tree.nnodes))]
    groups += [(idx,) for idx in range(tree.nnodes)]
    groups += list(itertools.combinations(range(tree.nnodes), 2))
    total_cells = sum(nstates ** len(group) for group in groups)
    tail = FAMILY_ERROR / (2 * len(CASES) * total_cells)
    checks = []
    for group in groups:
        size = nstates ** len(group)
        powers = nstates ** np.arange(len(group) - 1, -1, -1)
        reference_codes = states[:, group] @ powers
        sample_codes = samples[:, group] @ powers
        probability = np.bincount(reference_codes, weights=expected, minlength=size)
        probability = np.clip(probability, 0, 1)  # Only summation roundoff at 1.
        counts = np.bincount(sample_codes, minlength=size)
        lower = binom.ppf(tail, nreplicates, probability)
        upper = binom.isf(tail, nreplicates, probability)
        failures = np.flatnonzero((counts < lower) | (counts > upper))
        checks.append(
            {
                "nodes": list(group),
                "cells": size,
                "max_absolute_probability_error": float(
                    np.max(np.abs(counts / nreplicates - probability))
                ),
                "failed_cells": failures.tolist(),
                "passed": not bool(failures.size),
            }
        )

    root_counts = np.bincount(samples[:, tree.treenode.idx], minlength=nstates)
    return {
        "case": name,
        "configuration": case,
        "state_labels": list(labels),
        "nreplicates": nreplicates,
        "seed": seed,
        "total_checked_cells": total_cells,
        "per_cell_tail_probability": tail,
        "root_counts": root_counts.tolist(),
        "checks": checks,
        "passed": all(check["passed"] for check in checks),
        "seconds": time.perf_counter() - start,
    }


def main() -> None:
    """Write compact reproducible evidence and return failure if any gate fails."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nreplicates", type=int, default=20_000)
    parser.add_argument("--seed", type=int, default=BASE_SEED)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("results-discrete-analytic.json"),
    )
    args = parser.parse_args()
    if args.nreplicates < 1:
        parser.error("--nreplicates must be positive")
    streams = np.random.SeedSequence(args.seed).spawn(len(CASES))
    results = []
    for name, stream in zip(CASES, streams):
        result = check_case(name, args.nreplicates, int(stream.generate_state(1)[0]))
        results.append(result)
        print(
            f"{name}: passed={result['passed']} ({result['seconds']:.1f}s)", flush=True
        )
    source_paths = [
        Path(__file__),
        Path(toytree.__file__).parent / "pcm/src/simulation/sim_discrete.py",
        Path(toytree.__file__).parent / "pcm/src/discrete/markov_model.py",
        Path(toytree.__file__).parent / "pcm/src/_shared/validation.py",
    ]
    record = {
        "study": "Independent analytic validation of public discrete trait simulation",
        "base_seed": args.seed,
        "family_error_probability_bound": FAMILY_ERROR,
        "reference": (
            "Closed-form transition laws and enumerated full-tree joint distributions; "
            "no production CTMC probability kernel"
        ),
        "versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "toytree": toytree.__version__,
        },
        "source_sha256": {
            str(path.relative_to(Path(toytree.__file__).parent.parent)): hashlib.sha256(
                path.read_bytes()
            ).hexdigest()
            for path in source_paths
        },
        "results": results,
        "passed": all(result["passed"] for result in results),
    }
    args.output.write_text(json.dumps(record, indent=2) + "\n")
    if not record["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
