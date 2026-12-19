"""Independent checkpoint-audit checks; these do not enter fit-cache provenance."""

from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from validation.pcm_inference.analysis.audit_multivariate import (
    audit_record,
    gaussian_reference,
)
from validation.pcm_inference.multivariate_validation import multivariate_task
from validation.pcm_inference.run_validation import task_tree


@pytest.mark.parametrize("process", ["BM", "OU_scalar", "OU_diagonal"])
@pytest.mark.parametrize("noisy", [False, True])
def test_quadrature_audit_matches_external_mvmorph_moments(process, noisy):
    """Verify the audit evaluator independently against the stored R outputs."""
    folder = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
    cases = pd.read_csv(folder / "r_multivariate_cases.csv")
    ancestors = pd.read_csv(folder / "r_multivariate_ancestors.csv")
    cases = cases[
        (cases.process == process) & (cases.error == noisy) & ~cases.fixed_root
    ]
    y = np.array(
        [[0.1, -0.5], [-0.3, 0.2], [1.2, 0.7], [0.7, 1.1], [-0.4, -0.2], [1.4, 0.4]]
    )
    errors = (
        np.array(
            [
                np.diag(row)
                for row in np.linspace(0.01, 0.12, 12).reshape((6, 2), order="F")
            ]
        )
        if noisy
        else np.zeros((6, 2, 2))
    )
    for row in cases.itertuples(index=False):
        tree = toytree.tree(row.newick)
        for node in tree[:-1]:
            node._dist *= row.units
        tree._update()
        r = np.array([[row.R11, row.R12], [row.R12, row.R22]])
        ll, mean, covariance = gaussian_reference(
            tree,
            y,
            r,
            np.array([row.alpha1, row.alpha2]),
            np.array([row.root1, row.root2]),
            errors,
        )
        assert ll == pytest.approx(row.log_likelihood, abs=1e-9, rel=0)
        for reference in ancestors[ancestors.case == row.case].itertuples(index=False):
            node = tree.get_mrca_node(*reference.clade.split("|"))
            np.testing.assert_allclose(
                mean[node.idx], [reference.mean1, reference.mean2], atol=1e-9, rtol=0
            )
            np.testing.assert_allclose(
                np.diag(covariance[node.idx]),
                [reference.var1, reference.var2],
                atol=1e-9,
                rtol=0,
            )


@pytest.fixture
def record():
    """Create a small independent realization with runner-compatible task streams."""
    task = dict(
        id="multivariate/BM/0",
        suite="multivariate",
        model="BM",
        seed=22,
        ntips=8,
        replicate=0,
    )
    streams = np.random.SeedSequence(task["seed"]).spawn(3)
    tree_seed = int(np.random.default_rng(streams[1]).integers(2**31))
    tree, units, shape = task_tree(8, 0, tree_seed)
    result = multivariate_task(
        tree,
        units,
        "BM",
        np.random.default_rng(streams[0]),
        streams[2],
        task,
        nstarts=1,
    )
    result.update(task=task, branch_units=units, shape=shape)
    return result


def test_checkpoint_audit_regenerates_the_declared_observations(record):
    """Verify saved moments, parameters, density and exact simulation truth."""
    result = audit_record(record)
    assert result["n_ancestral_nodes"] == 7
    assert result["log_likelihood_absolute_error"] < 1e-12
    assert result["ancestral_covariance_absolute_error"] < 1e-12


@pytest.mark.parametrize("change", ["likelihood", "mean", "truth", "root_flag", "node"])
def test_checkpoint_corruption_is_detected(record, change):
    """Reject incorrect densities, moments, truth and reconstruction identities."""
    changed = deepcopy(record)
    if change == "likelihood":
        changed["log_likelihood"] += 0.1
    elif change == "mean":
        changed["ancestral"][0]["mean"][0] += 0.1
    elif change == "truth":
        changed["ancestral"][0]["truth"][0] += 0.1
    elif change == "root_flag":
        changed["ancestral"][0]["is_root"] = True
    else:
        changed["ancestral"][0]["node"] = 0
    with pytest.raises((ValueError, AssertionError)):
        audit_record(changed)
