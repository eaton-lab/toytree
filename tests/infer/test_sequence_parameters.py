"""Independent joint-model references and optimized-pruning differential checks."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

import toytree
from toytree.infer import (
    NucleotideModel,
    fit_sequence_tree,
    sequence_tree_loglikelihood,
)
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from toytree.pcm import simulate_sequence_alignment
from toytree.utils import ToytreeError

ROOT = Path(__file__).parents[2] / "validation" / "sequence_parameters"


def reference_module():
    """Load the frozen evaluator with its original package-relative imports."""
    spec = importlib.util.spec_from_file_location(
        "toytree.infer.src._reference_sequence_tree",
        ROOT / "reference_sequence_tree.py",
    )
    module = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(spec, module)
    return module


@pytest.mark.parametrize("name", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("ambiguity", ["missing", "likelihood"])
def test_reference_pruning(name, ambiguity):
    """Compare all fixed models and observation policies, including zero edges."""
    kwargs = (
        {} if name in ("JC69", "K80") else {"base_frequencies": [0.35, 0.15, 0.2, 0.3]}
    )
    if name == "GTR":
        kwargs["exchangeabilities"] = [1, 2, 3, 4, 5, 6]
    model = NucleotideModel(name, **kwargs)
    tree = toytree.tree("(((a:.1):.03,b:.2):.15,c:.3,d:.2):.7;")
    alignment = toytree.Alignment.from_string(
        ">a\nACGRN-ATAC\n>b\nAGGY?.ATTC\n>c\nTCRBNCATGC\n>d\nACGVNAATAC\n"
    )
    old = reference_module()._SequencePruning(tree, alignment, model, ambiguity)
    new = _SequencePruning(tree, alignment, model, ambiguity)
    lengths = np.array([n.dist for n in tree])
    for multiplier in (1, 0, 0.1, 10, 1):
        expected = old.evaluate(lengths * multiplier, gradient=True)
        actual = new.evaluate(lengths * multiplier, gradient=True)
        np.testing.assert_allclose(actual[0], expected[0], atol=1e-12)
        if expected[1] is not None:
            np.testing.assert_allclose(actual[1], expected[1], atol=1e-10)
    # Reused scratch buffers must not overwrite a previously returned result.
    saved = new.evaluate(lengths)[0]
    copy = saved.copy()
    new.evaluate(lengths * 2, gradient=True)
    np.testing.assert_array_equal(saved, copy)


@pytest.mark.parametrize(
    "mode", ["K80", "HKY85_kappa", "HKY85_frequencies", "HKY85_joint"]
)
def test_phangorn_joint_reference(mode):
    """Compare optimized likelihoods, parameters, and paths with phangorn."""
    fixture = json.loads((ROOT / "references.json").read_text())
    record = next(row for row in fixture["fits"] if row["mode"] == mode)
    model = NucleotideModel(
        "K80" if mode == "K80" else "HKY85",
        kappa=2,
        **(
            {}
            if mode == "K80"
            else {
                "base_frequencies": [0.35, 0.15, 0.2, 0.3]
                if mode == "HKY85_kappa"
                else [0.25] * 4
            }
        ),
    )
    selected = (
        ("base_frequencies",)
        if mode.endswith("frequencies")
        else ("kappa", "base_frequencies")
        if mode.endswith("joint")
        else ("kappa",)
    )
    tree = toytree.tree(fixture["tree"])
    initial = tree.write()
    alignment = toytree.Alignment(fixture["alignment"])
    fitted = fit_sequence_tree(
        tree, alignment, model=model, fit_parameters=selected, full=True
    )
    assert fitted["log_likelihood"] == pytest.approx(record["log_likelihood"], abs=2e-5)
    assert fitted["parameters"].loc["kappa", "fitted"] == pytest.approx(
        record["kappa"], abs=3e-3
    )
    np.testing.assert_allclose(
        fitted["base_frequencies"], [record[x] for x in "ACGT"], atol=2e-4
    )
    target = toytree.tree(record["newick"])
    for a in alignment.names:
        for b in alignment.names:
            assert fitted["tree"].distance.get_node_distance(a, b) == pytest.approx(
                target.distance.get_node_distance(a, b), abs=4e-4
            )
    assert tree.write() == initial
    assert model.exchangeabilities[1] == 2
    assert fitted["fitted_model"] is not model
    assert sequence_tree_loglikelihood(
        fitted["tree"], alignment, model=fitted["fitted_model"]
    ) == pytest.approx(fitted["log_likelihood"])


@pytest.mark.parametrize(
    "kwargs",
    [
        {"fit_parameters": "kappa"},
        {"fit_parameters": ["kappa", "kappa"]},
        {"fit_parameters": ["other"]},
        {"fit_parameters": ["kappa"], "kappa_bounds": (3, 4)},
        {"fit_parameters": ["kappa"], "kappa_bounds": (0, 4)},
        {"fit_parameters": ["base_frequencies"], "min_frequency": 0.25},
        {"fit_parameters": ["base_frequencies"], "min_frequency": np.nan},
        {"fit_parameters": ["base_frequencies"], "min_frequency": True},
    ],
)
def test_invalid_parameters(kwargs):
    """Reject invalid selections and infeasible starting values explicitly."""
    tree = toytree.tree("(a:.1,b:.2,c:.3);")
    alignment = toytree.Alignment({"a": "ACGT", "b": "AGGT", "c": "TCGA"})
    model = NucleotideModel("HKY85", kappa=2, base_frequencies=[0.25] * 4)
    with pytest.raises(ToytreeError):
        fit_sequence_tree(tree, alignment, model=model, **kwargs)


def test_unselected_defaults_and_unsupported():
    """Preserve the default fit and reject unsupported model estimation."""
    tree = toytree.tree("(a:.1,b:.2,c:.3);")
    alignment = simulate_sequence_alignment(
        tree, nsites=300, seed=4, return_type="alignment"
    )
    fit = fit_sequence_tree(tree, alignment, full=True)
    old = reference_module().fit_sequence_tree(tree, alignment, full=True)
    assert fit["log_likelihood"] == pytest.approx(old["log_likelihood"], abs=1e-8)
    assert not fit["parameters"].estimated.any()
    with pytest.raises(ToytreeError, match="Unsupported fit_parameters for JC69"):
        fit_sequence_tree(tree, alignment, fit_parameters=("kappa",))


def test_bound_and_root_allocations():
    """Report bounded kappa while preserving stem and grouped edge allocations."""
    model = NucleotideModel("K80", kappa=5)
    tree = toytree.tree("(((a:.1):.1,b:.2):.1,(c:.2,d:.2):.3):.7;")
    tree.treenode._dist = 0.7
    alignment = simulate_sequence_alignment(
        tree, nsites=1500, seed=42, model=model, return_type="alignment"
    )
    with pytest.warns(UserWarning, match="boundary"):
        fit = fit_sequence_tree(
            tree,
            alignment,
            model=NucleotideModel("K80", kappa=1),
            fit_parameters=("kappa",),
            kappa_bounds=(0.5, 1.5),
            full=True,
        )
    assert fit["parameters"].loc["kappa", "fitted"] == pytest.approx(1.5)
    assert fit["tree"].treenode.dist == 0.7
    assert [n.name for n in fit["tree"]] == [n.name for n in tree]
    for _, group in fit["edges"].dropna(subset=["group"]).groupby("group"):
        if len(group) > 1:
            np.testing.assert_allclose(
                group.fitted_length / group.fitted_length.sum(), group.allocation
            )


def test_workflow_parameter_fit_and_distance_bootstrap():
    """Keep bootstrap trees unchanged by primary-tree parameter estimation."""
    tree = toytree.tree("((a:.08,b:.15):.12,c:.2,d:.1);")
    model = NucleotideModel("K80", kappa=3)
    alignment = simulate_sequence_alignment(
        tree, nsites=500, model=model, seed=21, return_type="alignment"
    )
    result = toytree.infer.infer_distance_tree(
        alignment,
        branch_lengths="likelihood",
        model=model,
        nreplicates=2,
        seed=7,
        full=True,
    )
    assert result["fitting"]["likelihood"]["parameters"].loc["kappa", "estimated"]
    direct = toytree.infer.bootstrap_distance_tree(
        alignment,
        nreplicates=2,
        seed=7,
        distance_kwargs=result["settings"]["distance_kwargs"],
    )
    assert [t.write() for t in result["bootstrap"]["trees"]] == [
        t.write() for t in direct["trees"]
    ]


@pytest.mark.parametrize("newick", ["(a:.2,b:.3);", "(a:.1,b:.2,c:.3,d:.2);"])
def test_small_and_polytomy_parameter_fit(newick):
    """Fit valid small topologies without resolving or contracting their nodes."""
    tree = toytree.tree(newick)
    model = NucleotideModel("K80", kappa=3)
    alignment = simulate_sequence_alignment(
        tree, nsites=1000, model=model, seed=20, return_type="alignment"
    )
    fitted = fit_sequence_tree(
        tree, alignment, model=model, fit_parameters=("kappa",), full=True
    )
    assert fitted["tree"].nnodes == tree.nnodes
    assert fitted["tree"].get_topology_id() == tree.get_topology_id()
    assert fitted["log_likelihood"] >= fitted["initial_log_likelihood"] - 1e-8


def test_zero_start_and_failed_solver():
    """Find a finite interior start and reject an exhausted optimizer."""
    tree = toytree.tree("((a:.1,b:.2):.15,c:.3,d:.2);")
    model = NucleotideModel("HKY85", kappa=4, base_frequencies=[0.35, 0.15, 0.2, 0.3])
    alignment = simulate_sequence_alignment(
        tree, nsites=1000, model=model, seed=40, return_type="alignment"
    )
    zero = tree.set_node_data("dist", {n.idx: 0 for n in tree[:-1]})
    fitted = fit_sequence_tree(
        zero, alignment, model=model, fit_parameters=("kappa",), full=True
    )
    assert np.isfinite(fitted["log_likelihood"])
    assert fitted["initial_log_likelihood"] == -np.inf
    with pytest.raises(ToytreeError, match="converge|verification"):
        fit_sequence_tree(
            tree,
            alignment,
            model=model,
            fit_parameters=("kappa", "base_frequencies"),
            max_iter=1,
        )
