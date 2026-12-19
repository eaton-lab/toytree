#!/usr/bin/env python
"""Validate complete paired-character simulation by independent CTMC enumeration.

Generators are built explicitly from conditional directional rates. Reference
transition matrices use a Poisson uniformization series with a bounded omitted
tail, independently of the production eigendecomposition/exponential routines.
Full node assignments and aggregated compound/decoded-character events receive
simultaneous exact binomial sampling bounds.
"""

from __future__ import annotations

import itertools
import time

import numpy as np
from scipy.stats import binom, poisson

import toytree

BASE_SEED = 20260919
FAMILY_ERROR = 1e-6
NAMES = ("defence", "habitat")
LABELS = {"defence": ["z_absent", "a_present"], "habitat": ["z_open", "a_closed"]}
ASYMMETRIC = "((a:0.2,b:0.7)ancestor:0.35,c:1.1)root;"
# For each component, forward/reverse rates are listed at other state 0 and 1.
INDEPENDENT = {
    "first_gain": [0.7, 0.7],
    "first_loss": [0.5, 0.5],
    "second_gain": [0.6, 0.6],
    "second_loss": [0.4, 0.4],
}
DEPENDENT = {
    "first_gain": [0.15, 1.2],
    "first_loss": [1.2, 0.15],
    "second_gain": [0.15, 1.2],
    "second_loss": [1.2, 0.15],
}
CASES = {
    "independent_product_root": dict(
        newick=ASYMMETRIC,
        model="independent",
        rates=INDEPENDENT,
        root_prior=[0.14, 0.56, 0.06, 0.24],
    ),
    "independent_correlated_root": dict(
        newick=ASYMMETRIC,
        model="independent",
        rates=INDEPENDENT,
        root_prior=[0.45, 0.05, 0.05, 0.45],
    ),
    "dependent_asymmetric": dict(
        newick=ASYMMETRIC,
        model="dependent",
        rates=DEPENDENT,
        root_prior=[0.1, 0.2, 0.3, 0.4],
    ),
    "dependent_polytomy": dict(
        newick="(zero:0,short:0.000001,long:50)root;",
        model="dependent",
        rates=DEPENDENT,
        root_prior=[0.0, 1.0, 0.0, 0.0],
    ),
    "irreversible": dict(
        newick=ASYMMETRIC,
        model="dependent",
        rates={
            "first_gain": [0.2, 1.1],
            "first_loss": [0.0, 0.0],
            "second_gain": [0.7, 0.3],
            "second_loss": [0.0, 0.0],
        },
        root_prior=[0.8, 0.1, 0.1, 0.0],
    ),
    "zero_rates": dict(
        newick="(a:0,b:1,c:50)root;",
        model="independent",
        rates={
            "first_gain": [0.0, 0.0],
            "first_loss": [0.0, 0.0],
            "second_gain": [0.0, 0.0],
            "second_loss": [0.0, 0.0],
        },
        root_prior=[0.1, 0.2, 0.3, 0.4],
    ),
}


def generator(case):
    """Construct Q by explicit component flips in product order 00,01,10,11."""
    qmatrix = np.zeros((4, 4))
    rates = case["rates"]
    for first, second in itertools.product(range(2), repeat=2):
        source = 2 * first + second
        qmatrix[source, 2 * (1 - first) + second] = rates[
            "first_gain" if first == 0 else "first_loss"
        ][second]
        qmatrix[source, 2 * first + 1 - second] = rates[
            "second_gain" if second == 0 else "second_loss"
        ][first]
        qmatrix[source, source] = -qmatrix[source].sum()
    return qmatrix


def transition_law(case, duration):
    """Evaluate a positive uniformization series, retaining its tail bound.

    Summation is truncated only after the remaining Poisson probability is at
    most 2e-15. No state probability is clipped or repaired. This is a reference
    for small fixed study generators, not a general production CTMC routine.
    """
    qmatrix = generator(case)
    rate = float(np.max(-np.diag(qmatrix)))
    if rate == 0 or duration == 0:
        return np.eye(4)
    rate *= 1.1
    jump = np.eye(4) + qmatrix / rate
    mean = rate * duration
    maximum = int(poisson.isf(2e-15, mean))
    transition = np.zeros((4, 4))
    power = np.eye(4)
    for count in range(maximum + 1):
        transition += poisson.pmf(count, mean) * power
        power = power @ jump
    if poisson.sf(maximum, mean) > 2e-15:
        raise AssertionError("Reference Poisson tail exceeds its declared bound")
    return transition


def enumerate_distribution(tree, case):
    """Enumerate the complete joint distribution including internal truth."""
    states = np.array(list(itertools.product(range(4), repeat=tree.nnodes)))
    probability = np.asarray(case["root_prior"])[states[:, tree.treenode.idx]].copy()
    for node in tree:
        if node.up is not None:
            transition = transition_law(case, node.dist)
            probability *= transition[states[:, node.up.idx], states[:, node.idx]]
    np.testing.assert_allclose(probability.sum(), 1.0, atol=2e-12, rtol=0)
    assert np.min(probability) >= 0
    return states, probability


def sample_case(name, nreplicates=3000, seed=BASE_SEED):
    """Return public simulation outcomes with explicit decoding of both traits."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    rng = np.random.default_rng(seed)
    samples = np.empty((nreplicates, tree.nnodes, 2), dtype=np.int8)
    params = generator(case)
    for replicate in range(nreplicates):
        result = tree.pcm.simulate_discrete_correlated_trait(
            model=case["model"],
            params=params,
            names=NAMES,
            state_labels=LABELS,
            root_prior=case["root_prior"],
            seed=rng,
        )
        if (
            list(result.index) != list(range(tree.nnodes))
            or tuple(result.columns) != NAMES
        ):
            raise AssertionError("Public node or character order changed")
        expected_order = tuple(itertools.product(LABELS[NAMES[0]], LABELS[NAMES[1]]))
        if result.attrs["compound_states"] != expected_order:
            raise AssertionError("Public compound state ordering changed")
        np.testing.assert_allclose(result.attrs["qmatrix"], params, atol=1e-14)
        for component, feature in enumerate(NAMES):
            samples[replicate, :, component] = [
                LABELS[feature].index(value) for value in result[feature]
            ]
    return samples


def score_case(name, samples):
    """Score cached draws with exact simultaneous multinomial-cell bounds."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    n = len(samples)
    states, expected = enumerate_distribution(tree, case)
    compound_samples = 2 * samples[:, :, 0] + samples[:, :, 1]
    compound_groups = [tuple(range(tree.nnodes))]
    compound_groups += [(i,) for i in range(tree.nnodes)]
    compound_groups += list(itertools.combinations(range(tree.nnodes), 2))
    decoded_reference = np.stack((states // 2, states % 2), axis=-1).reshape(
        len(states), -1
    )
    decoded_samples = samples.reshape(n, -1)
    component_groups = [(i,) for i in range(2 * tree.nnodes)]
    component_groups += list(itertools.combinations(range(2 * tree.nnodes), 2))
    total = sum(4 ** len(g) for g in compound_groups) + sum(
        2 ** len(g) for g in component_groups
    )
    tail = FAMILY_ERROR / (2 * len(CASES) * total)
    checks = []
    for kind, base, reference, observed, groups in (
        ("compound", 4, states, compound_samples, compound_groups),
        ("decoded", 2, decoded_reference, decoded_samples, component_groups),
    ):
        for group in groups:
            size = base ** len(group)
            powers = base ** np.arange(len(group) - 1, -1, -1)
            probabilities = np.bincount(
                reference[:, group] @ powers, weights=expected, minlength=size
            )
            counts = np.bincount(observed[:, group] @ powers, minlength=size)
            # This explicit probability envelope exceeds the accumulated series
            # and summation error. Structural zeros retain exact zero bounds.
            error = 2e-12
            lower_probability = np.maximum(0.0, probabilities - error)
            upper_probability = np.minimum(1.0, probabilities + error)
            upper_probability[probabilities == 0] = 0
            lower = binom.ppf(tail, n, lower_probability)
            upper = binom.isf(tail, n, upper_probability)
            failures = np.flatnonzero((counts < lower) | (counts > upper))
            checks.append(
                dict(
                    kind=kind,
                    nodes_or_components=list(group),
                    cells=size,
                    max_absolute_probability_error=float(
                        np.max(np.abs(counts / n - probabilities))
                    ),
                    failed_cells=failures.tolist(),
                    passed=not bool(len(failures)),
                )
            )
    return dict(
        case=name,
        nreplicates=n,
        total_checked_cells=total,
        per_cell_tail_probability=tail,
        reference_probability_error_envelope=2e-12,
        root_counts=np.bincount(
            compound_samples[:, tree.treenode.idx], minlength=4
        ).tolist(),
        checks=checks,
        passed=all(c["passed"] for c in checks),
    )


def check_case(name, nreplicates=3000, seed=BASE_SEED):
    """Generate and score one reproducibly seeded complete-tree scenario."""
    started = time.perf_counter()
    report = score_case(name, sample_case(name, nreplicates, seed))
    report.update(
        configuration=CASES[name], seed=seed, seconds=time.perf_counter() - started
    )
    return report
