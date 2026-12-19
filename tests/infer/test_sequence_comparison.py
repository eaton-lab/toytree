"""Independent parameter counts, information criteria, and comparison behavior."""

import warnings

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose
from pandas.testing import assert_frame_equal

import toytree
from toytree.infer.src.likelihood import sequence_comparison as comparison
from toytree.utils import ToytreeError


@pytest.fixture(scope="module")
def example():
    """Use reproducible, moderately informative observations."""
    tree = toytree.tree("((a:.1,b:.15):.08,c:.2,d:.18);")
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    alignment = tree.pcm.simulate_sequence_alignment(
        1500, model=model, seed=21, return_type="alignment"
    )
    return tree, alignment


@pytest.mark.parametrize(
    "models",
    [
        None,
        [],
        "JC69",
        {},
        ["JC69", "jc69"],
        ["HKY"],
        [1],
        ["JC69+G+G"],
        ["GTR+I"],
        [True],
    ],
)
def test_invalid_candidates(example, models):
    """Do not infer a different model set from invalid input."""
    with pytest.raises(ToytreeError, match="model"):
        comparison.compare_sequence_models(*example, models)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"criterion": "AICC"},
        {"criterion": None},
        {"full": 1},
        {"on_error": "ignore"},
        {"ambiguity": "fractional"},
        {"ncategories": 1},
        {"ncategories": True},
        {"ncategories": 2.1},
        {"alpha": 0},
        {"alpha": True},
        {"alpha": np.nan},
        {"fit_kwargs": 1},
        {"fit_kwargs": {"model": None}},
        {"fit_kwargs": {"ambiguity": "missing"}},
        {"fit_kwargs": {"fit_parameters": ()}},
        {"fit_kwargs": {"max_iter": False}},
        {"fit_kwargs": {"max_iter": 0}},
        {"fit_kwargs": {"tol": np.nan}},
        {"fit_kwargs": {"max_length": 0}},
        {"fit_kwargs": {"alpha_bounds": (2, 3)}},
        {"fit_kwargs": {"alpha_bounds": (0, 1)}},
        {"fit_kwargs": {"alpha_bounds": ("0.1", "10")}},
        {"fit_kwargs": {"kappa_bounds": (3, 4)}},
        {"fit_kwargs": {"min_frequency": 0.25}},
        {"fit_kwargs": {"exchangeability_bounds": (2, 3)}},
    ],
)
def test_invalid_options_preflight(example, kwargs, monkeypatch):
    """Shared errors raise even when per-candidate failures would be recorded."""

    def unexpected(*args, **kw):
        pytest.fail("Fit started before invalid controls were rejected")

    monkeypatch.setattr(comparison, "fit_sequence_tree", unexpected)
    with pytest.raises(ToytreeError):
        comparison.compare_sequence_models(*example, **kwargs)


def test_counts_scores_and_explicit_fits(example):
    """Six family dimensions are 0,1,3,4,5,8, not counts of table rows."""
    tree, data = example
    original = tree.write()
    chars = data.to_numpy()
    names = ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"]
    result = comparison.compare_sequence_models(tree, data, names, full=True)
    table = result["comparison"]
    assert table.index.tolist() == names
    assert table.n_model_parameters.tolist() == [0, 1, 3, 4, 5, 8]
    assert (table.n_branch_parameters == 5).all()
    assert (table.n_rate_parameters == 0).all()
    assert (table.n_sites == 1500).all()
    for name, fit, dim in zip(names, result["fits"], [0, 1, 3, 4, 5, 8]):
        row = table.loc[name]
        k = 5 + dim
        score = toytree.infer.sequence_tree_loglikelihood(
            fit["tree"], data, model=fit["fitted_model"]
        )
        assert_allclose(row.log_likelihood, score, atol=1e-8)
        assert_allclose(row.AIC, -2 * score + 2 * k)
        assert_allclose(row.AICc, -2 * score + 2 * k + 2 * k * (k + 1) / (1500 - k - 1))
        assert_allclose(row.BIC, -2 * score + k * np.log(1500))
        assert fit["tree"] is not tree
    direct = toytree.infer.fit_sequence_tree(
        tree,
        data,
        model=toytree.infer.NucleotideModel("HKY85", base_frequencies=[0.25] * 4),
        fit_parameters=("kappa", "base_frequencies"),
        full=True,
    )
    assert_allclose(
        table.loc["HKY85", "log_likelihood"], direct["log_likelihood"], atol=1e-9
    )
    assert result["best_model"] == table.BIC.idxmin()
    assert result["best_fit"] is result["fits"][names.index(result["best_model"])]
    assert tree.write() == original
    assert np.array_equal(data.to_numpy(), chars)


def test_gamma_counts_and_reproducibility(example):
    """Gamma adds one parameter, independent of the fixed category count."""
    tree, _ = example
    data = tree.pcm.simulate_sequence_alignment(
        1200,
        seed=42,
        rate_mixture=toytree.infer.SiteRateMixture.discrete_gamma(0.5),
        return_type="alignment",
    )
    result = comparison.compare_sequence_models(
        tree, data, ["JC69", "JC69+G"], full=True
    )
    table = result["comparison"]
    assert table.n_parameters.tolist() == [5, 6]
    assert table.n_rate_parameters.tolist() == [0, 1]
    fitted = result["fits"][1]
    score = toytree.infer.sequence_tree_loglikelihood(
        fitted["tree"], data, rate_mixture=fitted["rate_mixture"]
    )
    assert_allclose(table.at["JC69+G", "log_likelihood"], score, atol=1e-8)
    assert table.at["JC69+G", "BIC"] < table.at["JC69", "BIC"]
    other = comparison.compare_sequence_models(tree, data, ["JC69+G"], ncategories=2)
    assert other.at["JC69+G", "n_parameters"] == 6


def test_order_criteria_and_dataframe_return(example):
    """Candidates have independent starts, common policies and named outputs."""
    a = comparison.compare_sequence_models(
        *example, ["jc69", "hky85"], criterion="AIC", full=True
    )
    b = comparison.compare_sequence_models(*example, ["HKY85", "JC69"], criterion="AIC")
    assert_frame_equal(a["comparison"], b.loc[["JC69", "HKY85"]])
    assert a["best_model"] == a["comparison"].AIC.idxmin()
    assert b.attrs["criterion"] == "AIC"


@pytest.mark.parametrize(
    "newick,count",
    [
        ("(a:.1,b:.2);", 1),
        ("((a:.1):.1,b:.2);", 1),
        ("((a:.1,b:.2):.1,(c:.2,d:.1):.1):.8;", 5),
        ("(((a:.1):.1,b:.2):.1,c:.2,d:.1):.8;", 5),
        ("(a:.1,b:.2,c:.2,d:.1):.8;", 4),
        ("((a:.1,b:.2,c:.2,d:.1):.2):.8;", 4),
    ],
)
def test_observable_edge_counts(newick, count):
    """Drawing roots/unary edges share sums; stems never count."""
    tree = toytree.tree(newick)
    data = tree.pcm.simulate_sequence_alignment(1000, seed=17, return_type="alignment")
    result = comparison.compare_sequence_models(tree, data, ["JC69"], full=True)
    row = result["comparison"].iloc[0]
    assert row.n_branch_parameters == count
    assert result["best_fit"]["tree"].treenode.dist == tree.treenode.dist


def test_unknown_columns_do_not_inflate_sample_size(example):
    """Retain original site multiplicities but exclude wholly unknown sites."""
    tree, data = example
    padded = {name: seq + "N-?." * 5 for name, seq in data.iter_sequences()}
    a = comparison.compare_sequence_models(tree, data, ["JC69"])
    b = comparison.compare_sequence_models(tree, padded, ["JC69"])
    assert b.at["JC69", "n_sites_input"] == 1520
    assert b.at["JC69", "n_sites"] == 1500
    assert_allclose(a[["AIC", "BIC", "AICc"]], b[["AIC", "BIC", "AICc"]], atol=1e-5)


def test_partial_observations_and_policy(example):
    """Ambiguity policy is common, and controls which columns are empty."""
    tree, data = example
    padded = {name: seq + "RN" for name, seq in data.iter_sequences()}
    a = comparison.compare_sequence_models(
        tree, padded, ["JC69"], ambiguity="likelihood"
    )
    b = comparison.compare_sequence_models(tree, padded, ["JC69"], ambiguity="missing")
    assert a.at["JC69", "n_sites"] == 1501
    assert b.at["JC69", "n_sites"] == 1500


def test_short_alignment_aicc_is_undefined():
    """A finite fit does not make an invalid small-sample correction usable."""
    tree = toytree.tree("(a:.1,b:.1,c:.1);")
    data = toytree.Alignment.from_string(">a\nAAAC\n>b\nAACC\n>c\nACCA\n")
    with pytest.warns(UserWarning, match="AICc undefined"):
        result = comparison.compare_sequence_models(
            tree, data, ["JC69"], criterion="AICc", full=True
        )
    row = result["comparison"].iloc[0]
    assert row.success and np.isfinite(row.AIC)
    assert not row.aicc_defined and np.isnan(row.AICc) and pd.isna(row["rank"])
    assert result["best_fit"] is None and result["best_model"] is None


def test_failure_records_and_summary_warning(example, monkeypatch):
    """Failed candidates cannot silently disappear or become winners."""
    original = comparison.fit_sequence_tree

    def fail_one(*args, **kwargs):
        if kwargs["model"].name == "K80":
            warnings.warn("warning before failure", UserWarning)
            raise ToytreeError("deliberate optimizer failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(comparison, "fit_sequence_tree", fail_one)
    with pytest.warns(UserWarning, match="1 failed fits") as caught:
        result = comparison.compare_sequence_models(
            *example, ["JC69", "K80"], on_error="record", full=True
        )
    assert len(caught) == 1
    row = result["comparison"].loc["K80"]
    assert np.isnan(row.BIC) and pd.isna(row["rank"]) and pd.isna(row.at_bound)
    assert "deliberate" in row.error and row.warnings == ("warning before failure",)
    assert result["best_model"] == "JC69" and not result["complete"]
    assert result["fits"][1] is None
    with pytest.raises(ToytreeError, match="failed for K80"):
        comparison.compare_sequence_models(*example, ["K80"])
    with pytest.raises(ToytreeError, match="All model comparison fits failed"):
        comparison.compare_sequence_models(*example, ["K80"], on_error="record")


def test_boundary_dimension_not_reduced(example, monkeypatch):
    """A constrained optimum retains nominal dimension and an explicit flag."""
    original = comparison.fit_sequence_tree

    def flagged(*args, **kwargs):
        fit = original(*args, **kwargs)
        fit["edges"].loc[0, "zero_bound"] = True
        fit["parameters"].loc["pi_A", "locally_flat"] = True
        return fit

    monkeypatch.setattr(comparison, "fit_sequence_tree", flagged)
    with pytest.warns(UserWarning, match="boundary or locally flat"):
        table = comparison.compare_sequence_models(*example, ["F81"])
    assert table.at["F81", "n_parameters"] == 8
    assert table.at["F81", "at_bound"] and table.at["F81", "locally_flat"]


def test_exact_ties_choose_name_independent_of_order(example, monkeypatch):
    """Exact IC ties use lexical names; rank reports the actual tie."""
    original = comparison.fit_sequence_tree

    def tied(*args, **kwargs):
        fit = original(*args, **kwargs)
        # K80 has one additional parameter: an improvement of one offsets AIC.
        fit["log_likelihood"] = -100 if kwargs["model"].name == "JC69" else -99
        return fit

    monkeypatch.setattr(comparison, "fit_sequence_tree", tied)
    result = comparison.compare_sequence_models(
        *example, ["K80", "JC69"], criterion="AIC", full=True
    )
    assert result["best_model"] == "JC69"
    assert result["comparison"]["rank"].tolist() == [1, 1]


def test_shared_invalid_data_never_recorded(example, monkeypatch):
    """Bad shared data are input errors, not an incomplete scientific comparison."""

    def unexpected(*args, **kwargs):
        pytest.fail("Invalid alignment reached fitting")

    monkeypatch.setattr(comparison, "fit_sequence_tree", unexpected)
    with pytest.raises(ToytreeError):
        comparison.compare_sequence_models(
            example[0], {"a": "AAA", "b": "AAA"}, on_error="record"
        )


def test_phangorn_information_criteria_reference():
    """Compare independent fitted scores, dimensions and all three criteria."""
    import json
    from pathlib import Path

    source = (
        Path(__file__).parents[2] / "validation/sequence_comparison/references.json"
    )
    reference = json.loads(source.read_text())
    names = ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"]
    names = [name + suffix for name in names for suffix in ("", "+G")]
    table = comparison.compare_sequence_models(
        toytree.tree(reference["tree"]), reference["alignment"], names
    )
    for name, row in zip(names, reference["fits"]):
        assert table.at[name, "n_parameters"] == row["df"]
        assert_allclose(
            table.at[name, "log_likelihood"], row["logLik"], rtol=0, atol=1e-4
        )
        for criterion in ["AIC", "AICc", "BIC"]:
            assert_allclose(
                table.at[name, criterion], row[criterion], rtol=0, atol=2e-4
            )
    assert table.BIC.idxmin() == table.AIC.idxmin() == "HKY85+G"


def test_rerooted_same_information_criteria(example):
    """Moving a drawing root does not add parameters or alter the comparison."""
    tree, data = example
    rooted = tree.root("a")
    a = comparison.compare_sequence_models(tree, data, ["JC69", "F81"])
    b = comparison.compare_sequence_models(rooted, data, ["JC69", "F81"])
    assert a.n_parameters.tolist() == b.n_parameters.tolist()
    assert_allclose(
        a[["AIC", "AICc", "BIC"]], b[["AIC", "AICc", "BIC"]], rtol=0, atol=1e-5
    )


@pytest.mark.parametrize("nsites", [3, 4, 5])
def test_aicc_denominator_boundary(nsites):
    """Independent arithmetic exactly below, at, and above n=k+1."""
    scores = comparison._criteria(-10.0, 3, nsites)
    assert scores["AIC"] == 26
    if nsites <= 4:
        assert np.isnan(scores["AICc"])
    else:
        assert scores["AICc"] == 50


def test_unordered_candidates_rejected(example):
    """A set cannot define the promised supplied candidate order."""
    with pytest.raises(ToytreeError, match="sequence"):
        comparison.compare_sequence_models(*example, {"JC69", "K80"})


def test_empty_padding_cannot_dilute_optimizer_tolerance(example):
    """Many empty columns neither relax fitting checks nor lose site indexing."""
    tree, data = example
    padded = {
        name: "N" * 5000 + seq + "?" * 5000 for name, seq in data.iter_sequences()
    }
    original = comparison.compare_sequence_models(tree, data, ["HKY85"], full=True)
    expanded = comparison.compare_sequence_models(tree, padded, ["HKY85"], full=True)
    assert expanded["n_sites_input"] == 11500
    assert expanded["n_sites"] == 1500
    a, b = original["best_fit"], expanded["best_fit"]
    assert a["log_likelihood"] == b["log_likelihood"]
    assert a["solver"]["evaluations"] == b["solver"]["evaluations"]
    sites = b["site_log_likelihoods"]
    assert len(sites) == 11500
    assert (sites.iloc[:5000] == 0).all() and (sites.iloc[-5000:] == 0).all()
    assert_allclose(sites.iloc[5000:6500], a["site_log_likelihoods"], atol=0, rtol=0)
    assert_allclose(sites.sum(), b["log_likelihood"], atol=1e-8)
