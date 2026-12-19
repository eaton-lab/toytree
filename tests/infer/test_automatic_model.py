"""High-level model intent, explicit composition, and replicate isolation."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.workflows._workflow_model import GROUPS, resolve_model
from toytree.utils import ToytreeError


@pytest.fixture
def data():
    """Simulate a short informative alignment with a known topology."""
    tree = toytree.tree("((a:.1,b:.12):.12,c:.2,d:.15);")
    return tree.pcm.simulate_sequence_alignment(700, seed=21, return_type="alignment")


@pytest.mark.parametrize("family", GROUPS)
@pytest.mark.parametrize("suffix", ["", "+G", "+G8"])
def test_resolution(family, suffix):
    """Resolve every model family and gamma category count deterministically."""
    model, mix, selected, alpha, settings = resolve_model(family + suffix)
    assert model.name == family and selected == GROUPS[family]
    assert alpha == bool(suffix)
    if suffix:
        assert mix.alpha == 1 and len(mix.rates) == (8 if suffix == "+G8" else 4)
    assert settings["fixed_parameters"] == ()


@pytest.mark.parametrize(
    "spec", ["GTR+I", "GTR+G1", "GTR+G0", "GTR+G-4", "GTR+G4+G", "", None, 4]
)
def test_invalid_specification(spec):
    """Reject unsupported families, suffixes and unidentified gamma shape."""
    with pytest.raises(ToytreeError):
        resolve_model(spec)


@pytest.mark.parametrize(
    "fixed", [("alpha",), ("exchangeabilities",), ("kappa", "kappa"), "kappa", None]
)
def test_invalid_fixed(fixed):
    """Reject groups that cannot be fixed under the requested model."""
    with pytest.raises(ToytreeError):
        resolve_model("K80", fixed_parameters=fixed)


def test_explicit_starts_and_fixed_groups():
    """Copy explicit starts and preserve fixed or custom mixture parameters."""
    original = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 8)
    q = original.q_matrix.copy()
    model, mix, selected, alpha, _ = resolve_model(
        original, mixture, ("kappa", "alpha")
    )
    assert selected == ("base_frequencies",) and not alpha
    np.testing.assert_array_equal(q, model.q_matrix)
    np.testing.assert_array_equal(q, original.q_matrix)
    assert mix.alpha == 0.7
    assert resolve_model(original, mixture, "all")[2:4] == ((), False)
    with pytest.raises(ToytreeError):
        resolve_model("HKY85+G", mixture)
    custom = toytree.infer.SiteRateMixture([0.5, 1.5])
    assert not resolve_model("GTR", custom)[3]


@pytest.mark.parametrize("family", GROUPS)
def test_automatic_refinement_equals_explicit(data, family):
    """Match independently composed model-and-length fits for every family."""
    model, mixture, groups, alpha, _ = resolve_model(family)
    original = data.to_numpy()
    starting = toytree.infer.infer_distance_tree(data)
    expected = toytree.infer.fit_sequence_tree(
        starting,
        data,
        model=model,
        fit_parameters=groups,
        full=True,
    )
    actual = toytree.infer.infer_distance_tree(
        data,
        model=family,
        branch_lengths="likelihood",
        full=True,
    )
    fitted = actual["fitting"]["likelihood"]
    assert fitted["log_likelihood"] == pytest.approx(
        expected["log_likelihood"], abs=1e-8
    )
    np.testing.assert_allclose(
        fitted["fitted_model"].q_matrix, expected["fitted_model"].q_matrix
    )
    np.testing.assert_array_equal(data.to_numpy(), original)


def test_gamma_refinement_equals_explicit(data):
    """Match explicit joint gamma and branch-length optimization."""
    model, mixture, groups, alpha, _ = resolve_model("JC69+G")
    expected = toytree.infer.fit_sequence_tree(
        toytree.infer.infer_distance_tree(data),
        data,
        model=model,
        rate_mixture=mixture,
        fit_alpha=True,
        full=True,
    )
    actual = toytree.infer.infer_distance_tree(
        data, model="JC69+G", branch_lengths="likelihood", full=True
    )
    assert actual["fitting"]["likelihood"]["parameters"].loc["alpha", "estimated"]
    assert actual["fitting"]["likelihood"]["log_likelihood"] == pytest.approx(
        expected["log_likelihood"], abs=1e-8
    )


def test_shared_distance_explicit_stages(data):
    """Reproduce preliminary fitting followed by fixed-model pair distances."""
    model = toytree.infer.NucleotideModel("K80")
    distances = toytree.infer.sequence_distance_matrix(data, model="JC69")
    initial = toytree.infer.matrix_to_bionj(distances)
    initial = toytree.infer.fit_distance_tree(initial, distances)
    fitted = toytree.infer.fit_sequence_tree(
        initial, data, model=model, fit_parameters=("kappa",), full=True
    )
    rates = fitted["fitted_model"].exchangeabilities
    expected = toytree.infer.sequence_distance_matrix_ml(
        data, model="K80", kappa=rates[1] / rates[0]
    )
    actual = toytree.infer.infer_distance_tree(
        data, model=model, distance_method="likelihood", full=True
    )
    np.testing.assert_allclose(actual["distances"]["distances"], expected, atol=1e-10)
    assert actual["model_estimation"]["fit"]["parameters"].loc["kappa", "estimated"]
    assert model.exchangeabilities[1] == 2


@pytest.mark.parametrize("ambiguity", ["missing", "likelihood"])
def test_complete_deletion_retains_identical_sites(data, ambiguity):
    """Use the same eligible columns for shared fitting and pair distances."""
    array = data.to_numpy()
    array[0, 0] = "N"
    array[1, 1] = "R"
    source = toytree.Alignment(array, names=data.names)
    usable = "ACGT" if ambiguity == "missing" else "ACGTRYSWKMBDHV"
    mask = np.isin(array, np.array(list(usable), dtype="S1")).all(axis=0)
    kwargs = dict(model="K80", distance_method="likelihood", full=True)
    actual = toytree.infer.infer_distance_tree(
        source,
        distance_kwargs={"deletion": "complete", "ambiguity": ambiguity},
        **kwargs,
    )
    expected = toytree.infer.infer_distance_tree(
        source.select_sites(mask), distance_kwargs={"ambiguity": ambiguity}, **kwargs
    )
    np.testing.assert_allclose(
        actual["distances"]["distances"], expected["distances"]["distances"]
    )
    np.testing.assert_array_equal(
        actual["model_estimation"]["retained_sites"], np.flatnonzero(mask)
    )


def test_bootstrap_reestimates_from_original_starts(data):
    """Match seeded manual resampling without carrying forward fitted values."""
    actual = toytree.infer.bootstrap_distance_tree(
        data, model="K80", distance_method="likelihood", nreplicates=3, seed=4
    )
    rng = np.random.default_rng(4)
    for tree, report in zip(actual["trees"], actual["model_estimations"]):
        source = data.select_sites(rng.integers(0, data.nsites, size=data.nsites))
        expected = toytree.infer.infer_distance_tree(
            source, model="K80", distance_method="likelihood", branch_lengths="joining"
        )
        assert tree.write() == expected.write()
        assert report["settings"]["model"].exchangeabilities[1] == 2


def test_failed_model_fits_keep_draws(data, monkeypatch):
    """Verify failed model fits keep draws."""
    import toytree.infer.src.workflows.sequence_bootstrap as module

    real = module.shared_ml_distances
    calls = []

    def fail(source, *args, **kwargs):
        calls.append(source.to_numpy())
        if len(calls) == 2:
            raise ToytreeError("injected model-fit failure")
        return real(source, *args, **kwargs)

    monkeypatch.setattr(module, "shared_ml_distances", fail)
    with pytest.warns(UserWarning):
        result = module.bootstrap_distance_tree(
            data,
            model="K80",
            distance_method="likelihood",
            nreplicates=3,
            seed=7,
            on_failure="report",
        )
    assert result["n_failed"] == 1 and result["support_denominator"] == 2
    assert result["model_estimations"][1] is None
    rng = np.random.default_rng(7)
    for array in calls:
        np.testing.assert_array_equal(
            array,
            data.select_sites(
                rng.integers(0, data.nsites, size=data.nsites)
            ).to_numpy(),
        )


@pytest.mark.parametrize(
    "kwargs",
    [
        {"distance_method": "likelihood", "distance_kwargs": {"model": "K80"}},
        {"branch_lengths": "likelihood", "fit_kwargs": {"fit_parameters": ()}},
        {"branch_lengths": "likelihood", "fit_kwargs": {"fit_alpha": True}},
        {"model": "GTR"},
    ],
)
def test_conflicts(data, kwargs):
    """Verify conflicts."""
    with pytest.raises(ToytreeError):
        toytree.infer.infer_distance_tree(data, **kwargs)


def test_likelihood_search_automatic_and_fixed(data):
    """Match explicit searches with automatic and fixed parameter groups."""
    start = toytree.infer.infer_distance_tree(data)
    for fixed, groups in [((), ("kappa",)), ("all", ())]:
        model = toytree.infer.NucleotideModel("K80", kappa=3)
        actual = toytree.infer.infer_likelihood_tree(
            data, model=model, fixed_parameters=fixed, full=True
        )
        expected = toytree.infer.search_sequence_tree_joint(
            start, data, model=model, fit_parameters=groups, full=True
        )
        assert actual["summary"]["log_likelihood"] == pytest.approx(
            expected["log_likelihood"], abs=1e-8
        )
        if fixed:
            np.testing.assert_array_equal(
                actual["fitted_model"].q_matrix, model.q_matrix
            )


def test_r_gtr_gamma_reference():
    """Independently rescore phangorn's jointly estimated fixed-topology fit."""
    from pathlib import Path

    import pandas as pd

    path = Path(__file__).resolve().parents[2] / "validation" / "automatic_model"
    frame = pd.read_csv(path / "alignment.csv")
    alignment = toytree.Alignment(dict(zip(frame.taxon, frame.sequence)))
    ref = pd.read_csv(path / "reference.csv").iloc[0]
    model = toytree.infer.NucleotideModel(
        "GTR",
        base_frequencies=list(map(float, ref.bf.split(";"))),
        exchangeabilities=list(map(float, ref.rates.split(";"))),
    )
    score = toytree.infer.sequence_tree_loglikelihood(
        toytree.tree(ref.newick),
        alignment,
        model=model,
        rate_mixture=toytree.infer.SiteRateMixture.discrete_gamma(ref.alpha),
    )
    assert score == pytest.approx(ref.log_likelihood, abs=1e-7)
    start, mixture, groups, alpha, _ = resolve_model("GTR+G")
    fit = toytree.infer.fit_sequence_tree(
        toytree.tree((path / "tree.nwk").read_text()),
        alignment,
        model=start,
        rate_mixture=mixture,
        fit_parameters=groups,
        fit_alpha=alpha,
        max_iter=2000,
        tol=1e-10,
        full=True,
    )
    assert fit["log_likelihood"] == pytest.approx(ref.log_likelihood, abs=1e-4)
    assert fit["rate_mixture"].alpha == pytest.approx(ref.alpha, abs=1e-3)
    np.testing.assert_allclose(
        fit["fitted_model"].base_frequencies, model.base_frequencies, atol=1e-4
    )


@pytest.mark.parametrize(
    "options",
    [
        {"distance_kwargs": {"max_distance": -1}},
        {"distance_kwargs": {"ambiguity": "fractional"}},
        {"distance_kwargs": {"deletion": "bad"}},
        {"fit_kwargs": {"max_iter": 0}},
        {"fit_kwargs": {"alignment": {}}},
        {"fit_kwargs": {"ambiguity": "missing"}},
    ],
)
def test_invalid_ml_bootstrap_controls_do_not_consume_rng(data, options):
    """Invalid controls are not classified as biological replicate failures."""
    rng = np.random.default_rng(41)
    state = repr(rng.bit_generator.state)
    with pytest.raises(ToytreeError):
        toytree.infer.bootstrap_distance_tree(
            data,
            distance_method="likelihood",
            seed=rng,
            nreplicates=1,
            on_failure="report",
            **options,
        )
    assert repr(rng.bit_generator.state) == state


def test_fixed_values_remain_fixed_after_optimization(data):
    """Free frequencies and lengths do not alter fixed kappa or gamma shape."""
    model = toytree.infer.NucleotideModel(
        "HKY85",
        kappa=3,
        base_frequencies=[0.1, 0.2, 0.3, 0.4],
    )
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7)
    result = toytree.infer.infer_distance_tree(
        data,
        branch_lengths="likelihood",
        model=model,
        rate_mixture=mixture,
        fixed_parameters=("kappa", "alpha"),
        full=True,
    )
    fitted = result["fitting"]["likelihood"]
    assert fitted["fitted_model"].exchangeabilities[1] == pytest.approx(3)
    assert fitted["rate_mixture"].alpha == 0.7
    assert not fitted["parameters"].loc["kappa", "estimated"]
    assert not fitted["parameters"].loc["alpha", "estimated"]
    np.testing.assert_array_equal(model.base_frequencies, [0.1, 0.2, 0.3, 0.4])


def test_all_shared_fits_fail_without_fallback(data, monkeypatch):
    """All failed model fits leave support undefined and retain every draw."""
    from functools import wraps

    from toytree.infer.src.likelihood import sequence_tree

    @wraps(sequence_tree.fit_sequence_tree)
    def fail(*args, **kwargs):
        raise ToytreeError("injected shared fit failure")

    monkeypatch.setattr(sequence_tree, "fit_sequence_tree", fail)
    with pytest.warns(UserWarning):
        result = toytree.infer.bootstrap_distance_tree(
            data,
            model="K80",
            distance_method="likelihood",
            nreplicates=2,
            seed=4,
            on_failure="report",
        )
    assert result["n_failed"] == 2
    assert result["support_denominator"] == 0
    assert result["consensus"] is None
    assert result["replicates"].error.str.contains("Preliminary shared-model").all()


def test_likelihood_bootstrap_gamma_starts_and_explicit_resampling(data):
    """Joint-search gamma replicates start independently and match manual draws."""
    kwargs = dict(model="K80+G", search_kwargs={"max_cycles": 0}, full=True)
    with pytest.warns(UserWarning):
        actual = toytree.infer.bootstrap_likelihood_tree(
            data,
            model="K80+G",
            nreplicates=2,
            seed=9,
            search_kwargs={"max_cycles": 0},
            on_incomplete="include",
        )
    rng = np.random.default_rng(9)
    for search in actual["searches"]:
        columns = rng.integers(0, data.nsites, size=data.nsites)
        explicit = toytree.infer.infer_likelihood_tree(
            data.select_sites(columns), **kwargs
        )
        assert search["log_likelihood"] == pytest.approx(
            explicit["search"]["log_likelihood"]
        )
        assert search["rate_mixture"].alpha == explicit["rate_mixture"].alpha
    assert actual["estimation_settings"]["rate_mixture"].alpha == 1
