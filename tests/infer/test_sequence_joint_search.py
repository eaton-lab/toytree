"""Alternating search checked against independently called component methods."""

import warnings

import numpy as np
import pytest

import toytree
from toytree.infer.src.search import sequence_joint_search as module
from toytree.utils import ToytreeError


@pytest.fixture
def example():
    """Create a named alignment with an incorrect starting topology."""
    truth = toytree.tree("((a:.1,b:.15):.12,(c:.12,d:.15):.13,e:.2);")
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    aln = truth.pcm.simulate_sequence_alignment(
        500, model=model, seed=37, return_type="alignment"
    )
    start = toytree.tree("((a:.1,c:.15):.12,(b:.12,d:.15):.13,e:.2);")
    return start, aln, model


def run(example, **kwargs):
    """Suppress expected incomplete/boundary warnings in comparison tests."""
    tree, aln, model = example
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return module.search_sequence_tree_joint(
            tree, aln, model=model, fit_parameters=("kappa",), full=True, **kwargs
        )


def test_explicit_alternation_and_ownership(example):
    """Replay every stage with independent public component calls."""
    tree, aln, model = example
    tree[0].custom = {"values": [1]}
    before = tree.write()
    seqs, params = aln.to_dict(), model.q_matrix.copy()
    result = run(
        example, max_cycles=3, max_rounds=2, max_refits=40, max_evaluations=200
    )
    # Normalization does not affect these unrooted initial lengths or model.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

        normalized = EdgeLikelihoodCache(tree, aln, model).materialize()
        best = toytree.infer.fit_sequence_tree(
            normalized, aln, model=model, fit_parameters=("kappa",), full=True
        )
        assert result["initial_fit"]["log_likelihood"] == best["log_likelihood"]
        for index, search in enumerate(result["searches"]):
            row = result["history"].query('stage == "topology"').iloc[index]
            previous = result["history"].iloc[: row.name]
            direct = toytree.infer.search_sequence_tree(
                best["tree"],
                aln,
                model=best["fitted_model"],
                rate_mixture=best["rate_mixture"],
                max_rounds=2,
                max_evaluations=200 - int(previous.proposals.sum()),
                max_refits=40 - int(previous.full_refits.sum()),
                full=True,
            )
            assert search["log_likelihood"] == direct["log_likelihood"]
            if direct["log_likelihood"] > best["log_likelihood"] + 1e-6:
                best = direct["best_fit"]
            if index + 1 < len(result["parameter_fits"]):
                direct_fit = toytree.infer.fit_sequence_tree(
                    best["tree"],
                    aln,
                    model=best["fitted_model"],
                    rate_mixture=best["rate_mixture"],
                    fit_parameters=("kappa",),
                    full=True,
                )
                assert (
                    result["parameter_fits"][index + 1]["log_likelihood"]
                    == direct_fit["log_likelihood"]
                )
                if direct_fit["log_likelihood"] > best["log_likelihood"] + 1e-6:
                    best = direct_fit
    assert result["log_likelihood"] == best["log_likelihood"]
    assert result["tree"].get_topology_id() == best["tree"].get_topology_id()
    actual = toytree.infer.sequence_tree_loglikelihood(
        result["tree"],
        aln,
        model=result["fitted_model"],
        rate_mixture=result["rate_mixture"],
    )
    assert actual == pytest.approx(result["log_likelihood"], abs=1e-9)
    assert (np.diff(result["history"].best_log_likelihood) >= 0).all()
    assert result["full_refits"] == result["history"].full_refits.sum()
    assert result["proposals"] == result["history"].proposals.sum()
    assert tree.write() == before and aln.to_dict() == seqs
    np.testing.assert_array_equal(model.q_matrix, params)
    result["tree"].get_nodes(tree[0].name)[0].custom["values"].append(2)
    assert tree[0].custom == {"values": [1]}


@pytest.mark.parametrize(
    "options,reason",
    [
        ({"max_cycles": 0}, "max_cycles"),
        ({"max_evaluations": 0}, "max_evaluations"),
        ({"max_refits": 1}, "max_refits"),
        ({"max_refits": 2}, "max_refits"),
        ({"max_rounds": 0, "max_cycles": 2}, "max_cycles"),
        ({"max_evaluations": 1}, "max_evaluations"),
    ],
)
def test_budgets(example, options, reason):
    """Global limits include all initial and failed full-fit calls."""
    result = run(example, **options)
    assert result["stop_reason"] == reason
    assert not result["complete"] and not result["neighborhood_verified"]
    assert result["full_refits"] <= options.get("max_refits", 100)
    assert result["proposals"] <= options.get("max_evaluations", 1000)
    assert result["full_refits"] == result["history"].full_refits.sum()
    assert result["proposals"] == result["history"].proposals.sum()


@pytest.mark.parametrize(
    "option,value",
    [
        ("max_cycles", True),
        ("max_cycles", -1),
        ("max_cycles", 1.2),
        ("max_refits", 0),
        ("max_refits", True),
        ("max_evaluations", -1),
        ("max_rounds", False),
        ("verify_neighbors", 1),
        ("fit_alpha", "yes"),
        ("full", 1),
        ("max_length", np.inf),
        ("tol", 0),
        ("improvement_tol", 0),
    ],
)
def test_validation_before_fit(example, monkeypatch, option, value):
    """Bad controls are rejected before expensive fitting."""

    def unexpected(*args, **kwargs):
        pytest.fail("fit called before validation")

    monkeypatch.setattr(module, "fit_sequence_tree", unexpected)
    tree, aln, model = example
    with pytest.raises(ToytreeError):
        module.search_sequence_tree_joint(tree, aln, model=model, **{option: value})


def test_later_fit_failure_retains_pair(example, monkeypatch):
    """A failed parameter refit cannot partially replace the tree/model pair."""
    original = module.fit_sequence_tree
    calls = []

    def failing(*args, **kwargs):
        calls.append(1)
        if len(calls) == 2:
            raise ToytreeError("injected parameter failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(module, "fit_sequence_tree", failing)
    result = run(example, max_rounds=1)
    assert result["stop_reason"] == "numerical_failure"
    assert result["parameter_fits"][-1] is None
    assert "injected parameter failure" in result["errors"][0]
    assert result["full_refits"] == 2 + result["searches"][0]["full_refits"]
    score = toytree.infer.sequence_tree_loglikelihood(
        result["tree"],
        example[1],
        model=result["fitted_model"],
        rate_mixture=result["rate_mixture"],
    )
    assert score == result["log_likelihood"]


def test_first_failure_raises(example, monkeypatch):
    """No tree is returned without a verified initial parameter fit."""

    def fail(*args, **kwargs):
        raise ToytreeError("injected first failure")

    monkeypatch.setattr(module, "fit_sequence_tree", fail)
    with pytest.raises(ToytreeError, match="injected first failure"):
        run(example)


@pytest.mark.parametrize("reported", [np.nan, np.inf, 100.0])
def test_invalid_score_retains_incumbent(example, monkeypatch, reported):
    """Full rescoring rejects a falsely reported improvement."""
    original = module.search_sequence_tree

    def corrupt(*args, **kwargs):
        result = original(*args, **kwargs)
        result["best_fit"]["log_likelihood"] += reported
        return result

    monkeypatch.setattr(module, "search_sequence_tree", corrupt)

    original_private = module._search_sequence_tree

    def corrupt_private(*args, **kwargs):
        result = original_private(*args, **kwargs)
        result["best_fit"]["log_likelihood"] += reported
        return result

    monkeypatch.setattr(module, "_search_sequence_tree", corrupt_private)
    result = run(example, max_rounds=1)
    assert result["stop_reason"] == "numerical_failure"
    assert result["log_likelihood"] == result["initial_fit"]["log_likelihood"]
    assert result["searches"] == (None,)
    assert result["full_refits"] == result["history"].full_refits.sum()


def test_padding_and_empty_sites(example):
    """Unknown padding changes reports, not the optimization or seeded result."""
    tree, aln, model = example
    padded = toytree.Alignment({n: "NN" + s + "--" for n, s in aln.iter_sequences()})
    a = run(example, max_cycles=1, max_rounds=1)
    b = run((tree, padded, model), max_cycles=1, max_rounds=1)
    assert a["log_likelihood"] == b["log_likelihood"]
    assert b["nsites_used"] == aln.nsites and b["nsites"] == aln.nsites + 4
    for fit in b["parameter_fits"]:
        if fit:
            assert len(fit["site_log_likelihoods"]) == padded.nsites
            assert fit["site_log_likelihoods"].iloc[[0, 1, -2, -1]].eq(0).all()
    for search in b["searches"]:
        for key in ("initial_fit", "best_fit"):
            assert len(search[key]["site_log_likelihoods"]) == padded.nsites
    with pytest.raises(ToytreeError, match="observed"):
        run((tree, toytree.Alignment({n: "NN" for n in aln.names}), model))


def test_default_return_and_fixed_model(example):
    """The new entry point returns an owned tree unless diagnostics are requested."""
    tree, aln, model = example
    with pytest.warns(RuntimeWarning, match="max_cycles"):
        result = toytree.infer.search_sequence_tree_joint(
            tree, aln, model=model, max_cycles=0
        )
    assert isinstance(result, toytree.ToyTree) and result is not tree


def test_completed_coordinate_stall(example):
    """Completion requires both stages, and audits describe only fixed models."""
    result = run(example, max_cycles=6, verify_neighbors=True)
    assert result["complete"] and result["stop_reason"] == "coordinate_stall"
    assert result["neighborhood_verified"]
    assert result["searches"][-1]["search_complete"]
    assert not result["history"].iloc[-1].accepted


@pytest.mark.parametrize(
    "name,selected",
    [
        ("F81", ("base_frequencies",)),
        ("TN93", ("kappa",)),
        ("GTR", ("exchangeabilities",)),
    ],
)
def test_model_families(example, name, selected):
    """Selected reversible families pass through the same component fitter."""
    tree, aln, _ = example
    model = toytree.infer.NucleotideModel(
        name,
        base_frequencies=[0.3, 0.2, 0.2, 0.3],
        **(
            {"kappa": (2, 3)}
            if name == "TN93"
            else {"exchangeabilities": [1, 2, 1, 1, 2, 1]}
            if name == "GTR"
            else {}
        ),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = toytree.infer.search_sequence_tree_joint(
            tree,
            aln,
            model=model,
            fit_parameters=selected,
            max_cycles=1,
            max_rounds=1,
            full=True,
        )
    assert result["fitted_model"].name == name
    assert result["fit_parameters"] == selected
    assert result["full_refits"] > 1


def test_gamma_shape_and_rescore(example):
    """Gamma shape is refitted between searches and retained for rescoring."""
    tree, _, model = example
    truth = toytree.rtree.baltree(5, treeheight=0.4).unroot()
    truth = truth.set_node_data("name", dict(zip(range(5), tree.get_tip_labels())))
    generating = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4)
    aln = truth.pcm.simulate_sequence_alignment(
        1000, model=model, rate_mixture=generating, seed=17, return_type="alignment"
    )
    initial = toytree.infer.SiteRateMixture.discrete_gamma(1.5, 4)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = module.search_sequence_tree_joint(
            tree,
            aln,
            model=model,
            rate_mixture=initial,
            fit_parameters=("kappa",),
            fit_alpha=True,
            max_cycles=2,
            max_rounds=1,
            full=True,
        )
    assert result["fit_alpha"]
    assert result["parameter_fits"][0]["parameters"].loc["alpha", "estimated"]
    score = toytree.infer.sequence_tree_loglikelihood(
        result["tree"],
        aln,
        model=result["fitted_model"],
        rate_mixture=result["rate_mixture"],
    )
    assert score == pytest.approx(result["log_likelihood"], abs=1e-9)
    assert initial.alpha == 1.5


def test_exact_completion_budgets(example):
    """Reaching a budget exactly does not undo checks already completed."""
    result = run(example, max_cycles=6)
    assert result["complete"]
    exact = run(
        example,
        max_cycles=6,
        max_refits=result["full_refits"],
        max_evaluations=result["proposals"],
    )
    assert exact["complete"]
    assert exact["log_likelihood"] == result["log_likelihood"]


def test_failed_topology_initial_fit(example, monkeypatch):
    """A failed topology initial fit costs one fit and retains the incumbent."""
    monkeypatch.setenv("TOYTREE_JOINT_STARTS", "all")

    def fail(*args, **kwargs):
        raise ToytreeError("injected topology failure")

    monkeypatch.setattr(module, "search_sequence_tree", fail)
    monkeypatch.setattr(module, "_search_sequence_tree", fail)
    result = run(example)
    assert result["stop_reason"] == "numerical_failure"
    assert result["full_refits"] == 2 and result["proposals"] == 0
    assert result["searches"] == (None,)
    assert result["best_fit"] is result["initial_fit"]


def test_programming_errors_propagate(example, monkeypatch):
    """Unexpected programming errors must not be hidden as numerical failures."""

    def fail(*args, **kwargs):
        raise KeyError("unexpected")

    monkeypatch.setattr(module, "search_sequence_tree", fail)
    monkeypatch.setattr(module, "_search_sequence_tree", fail)
    with pytest.raises(KeyError, match="unexpected"):
        run(example)


@pytest.mark.parametrize("query", ["kappa", ("kappa", "kappa"), ("not_a_parameter",)])
def test_parameter_selection_errors(example, query):
    """Keep component selection validation and do not silently ignore names."""
    tree, aln, model = example
    with pytest.raises(ToytreeError):
        module.search_sequence_tree_joint(tree, aln, model=model, fit_parameters=query)


def test_rooted_start_and_internal_metadata(example):
    """Normalize drawing roots and copy tip features while clearing internals."""
    tree, aln, model = example
    rooted = tree.root("a")
    rooted.treenode._dist = 2
    for node in rooted[rooted.ntips :]:
        node.name = "old_relationship"
        node.support = 0.8
    before = rooted.write()
    result = run((rooted, aln, model), max_cycles=0)
    assert not result["tree"].is_rooted() and result["tree"].treenode.dist == 0
    assert all(not n.name for n in result["tree"][result["tree"].ntips :])
    assert rooted.write() == before


@pytest.mark.parametrize("ambiguity", ["likelihood", "missing"])
def test_ambiguity_and_row_order(example, ambiguity):
    """Observed partial codes retain the selected policy in all stages."""
    tree, aln, model = example
    seqs = aln.to_dict()
    for name in seqs:
        seqs[name] = "AR?N" + seqs[name]
    observed = toytree.Alignment(seqs)
    reordered = observed.select_taxa(list(reversed(observed.names)))
    a = run((tree, observed, model), ambiguity=ambiguity, max_cycles=1, max_rounds=1)
    b = run((tree, reordered, model), ambiguity=ambiguity, max_cycles=1, max_rounds=1)
    assert a["log_likelihood"] == b["log_likelihood"]
    score = toytree.infer.sequence_tree_loglikelihood(
        a["tree"],
        observed,
        model=a["fitted_model"],
        ambiguity=ambiguity,
        rate_mixture=a["rate_mixture"],
    )
    assert score == pytest.approx(a["log_likelihood"], abs=1e-9)


def test_unselected_parameters_stay_fixed(example):
    """Refitting kappa cannot alter fixed frequencies or a fixed rate mixture."""
    _, _, model = example
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.8, 4)
    result = run(example, rate_mixture=mixture, max_cycles=1, max_rounds=1)
    np.testing.assert_array_equal(
        result["fitted_model"].base_frequencies, model.base_frequencies
    )
    assert result["rate_mixture"] == mixture


def test_incomplete_stage_does_not_claim_stall(example):
    """A zero-round stage stays incomplete even with no parameter improvement."""
    result = run(example, max_rounds=0, max_cycles=1)
    assert not result["searches"][0]["search_complete"]
    assert not result["complete"]
    assert result["stop_reason"] == "max_cycles"


def test_joint_audit_public_replay(example):
    """Each scored neighbor agrees with independent public topology/fit calls."""
    base = run(example, verify_neighbors=True)
    result = run(example, verify_neighbors=True, verify_joint_neighbors=True)
    assert result["joint_neighborhood_verified"] and result["complete"]
    assert result["neighborhood_verified"]
    assert not base["joint_neighborhood_verified"] and not base["joint_audits"]
    audit = result["joint_audits"][0]
    assert audit["baseline_fit"]["log_likelihood"] == base["log_likelihood"]
    assert audit["complete"] and len(audit["fits"]) == 4
    assert result["full_refits"] == base["full_refits"] + 4
    assert result["proposals"] == base["proposals"] + 4
    assert result["log_likelihood"] == base["log_likelihood"]
    independent = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for neighbor in toytree.mod.iter_nni_n(base["tree"], order="sorted"):
            fit = toytree.infer.fit_sequence_tree(
                neighbor,
                example[1],
                model=base["fitted_model"],
                rate_mixture=base["rate_mixture"],
                fit_parameters=("kappa",),
                full=True,
            )
            independent[fit["tree"].get_topology_id()] = fit["log_likelihood"]
    for fit in audit["fits"]:
        assert fit["log_likelihood"] == pytest.approx(
            independent[fit["tree"].get_topology_id()], abs=1e-6
        )
    assert result["full_refits"] == result["history"].full_refits.sum()
    assert result["proposals"] == result["history"].proposals.sum()


@pytest.mark.parametrize("budget", ["max_refits", "max_evaluations"])
@pytest.mark.parametrize("extra", [0, 1, 3, 4])
def test_joint_audit_budget_boundaries(example, budget, extra):
    """Incomplete audits cannot certify a neighborhood, including zero allowance."""
    base = run(example, verify_neighbors=True)
    key = "full_refits" if budget == "max_refits" else "proposals"
    result = run(
        example,
        verify_neighbors=True,
        verify_joint_neighbors=True,
        **{budget: base[key] + extra},
    )
    assert result[key] == base[key] + extra
    assert result["complete"] == (extra == 4)
    assert result["joint_neighborhood_verified"] == (extra == 4)
    if extra < 4:
        assert result["stop_reason"] == budget
        assert not result["joint_audits"][-1]["complete"]
    assert result["full_refits"] == result["history"].full_refits.sum()
    assert result["proposals"] == result["history"].proposals.sum()


@pytest.mark.parametrize("failure", ["raise", "nan", "incorrect", "programming"])
def test_joint_audit_failures(example, monkeypatch, failure):
    """Failed or misreported fits preserve the last verified pair."""
    # Injection ordinals assume the default schedule performs every fit.
    monkeypatch.setenv("TOYTREE_JOINT_STARTS", "all")
    base = run(example, verify_neighbors=True)
    original = module.fit_sequence_tree
    calls = 0

    def fail(*args, **kwargs):
        nonlocal calls
        calls += 1
        if calls == len(base["parameter_fits"]) + 2:
            if failure == "raise":
                raise ToytreeError("audit fit failed")
            if failure == "programming":
                raise TypeError("programming error")
            result = original(*args, **kwargs)
            result["log_likelihood"] += np.nan if failure == "nan" else 100
            return result
        return original(*args, **kwargs)

    monkeypatch.setattr(module, "fit_sequence_tree", fail)
    if failure == "programming":
        with pytest.raises(TypeError, match="programming error"):
            run(example, verify_neighbors=True, verify_joint_neighbors=True)
        return
    result = run(example, verify_neighbors=True, verify_joint_neighbors=True)
    assert result["stop_reason"] == "numerical_failure"
    assert not result["complete"] and not result["joint_neighborhood_verified"]
    assert result["joint_audits"][-1]["fits"][-1] is None
    assert result["log_likelihood"] == base["log_likelihood"]
    assert result["full_refits"] == base["full_refits"] + 2


def test_joint_padding_and_validation(example):
    """Restore omitted sites in every audit fit and reject invalid controls."""
    tree, aln, model = example
    padded = toytree.Alignment({n: "NN" + s + "--" for n, s in aln.iter_sequences()})
    result = run((tree, padded, model), verify_joint_neighbors=True)
    for audit in result["joint_audits"]:
        for fit in audit["fits"]:
            assert len(fit["site_log_likelihoods"]) == padded.nsites
            assert fit["site_log_likelihoods"].iloc[[0, 1, -2, -1]].eq(0).all()
    with pytest.raises(ToytreeError, match="verify_joint_neighbors"):
        run(example, verify_joint_neighbors=1)


@pytest.mark.parametrize("ending", ["cycle", "failure", "budget", "continue"])
def test_improving_audit_retained_and_restarted(example, monkeypatch, ending):
    """Force a premature coordinate stall; real joint neighbor fits can escape."""
    # The synthetic fit sequence models the default all-starts schedule.
    monkeypatch.setenv("TOYTREE_JOINT_STARTS", "all")
    original_fit = module.fit_sequence_tree
    original_search = module.search_sequence_tree
    fits = []
    searches = 0

    def premature(tree, aln, **kwargs):
        nonlocal searches
        searches += 1
        if searches > 1:
            return original_search(tree, aln, **kwargs)
        fit = fits[0]
        return dict(
            best_fit=fit,
            initial_fit=fit,
            proposals=0,
            full_refits=1,
            search_complete=True,
            neighborhood_verified=False,
            stop_reason="no_improving_nni",
            errors=[],
        )

    def fitting(*args, **kwargs):
        if len(fits) == 1:
            result = fits[0]  # A nonimproving parameter stage triggers the audit.
        elif ending == "failure" and len(fits) == 5:
            raise ToytreeError("failure after an improving audited neighbor")
        else:
            result = original_fit(*args, **kwargs)
        fits.append(result)
        return result

    monkeypatch.setattr(module, "fit_sequence_tree", fitting)
    monkeypatch.setattr(module, "search_sequence_tree", premature)
    result = run(
        example,
        verify_joint_neighbors=True,
        max_cycles=5 if ending == "continue" else 1,
        max_refits=6 if ending == "budget" else 100,
    )
    assert result["log_likelihood"] > result["initial_log_likelihood"] + 1e-6
    audit = result["joint_audits"][0]
    assert any(result["history"].query('stage == "joint_neighbor"').accepted)
    if ending == "continue":
        assert searches > 1
    else:
        assert not result["complete"] and not result["joint_neighborhood_verified"]
        assert (
            result["stop_reason"]
            == {
                "cycle": "max_cycles",
                "failure": "numerical_failure",
                "budget": "max_refits",
            }[ending]
        )
    score = toytree.infer.sequence_tree_loglikelihood(
        result["tree"],
        example[1],
        model=result["fitted_model"],
        rate_mixture=result["rate_mixture"],
    )
    assert score == result["log_likelihood"]
    assert audit["complete"] == (ending in ("cycle", "continue"))


def test_joint_audit_exhaustive_small_tree(example):
    """Compare the audited result with independent fits of all 15 topologies."""
    tree, aln, model = example
    found = [tree]
    seen = {tree.get_topology_id()}
    for source in found:
        for neighbor in toytree.mod.iter_nni_n(source, order="sorted"):
            key = neighbor.get_topology_id()
            if key not in seen:
                seen.add(key)
                found.append(neighbor)
    assert len(found) == 15
    scores = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for topology in found:
            fit = toytree.infer.fit_sequence_tree(
                topology,
                aln,
                model=model,
                fit_parameters=("kappa",),
                full=True,
            )
            score = toytree.infer.sequence_tree_loglikelihood(
                fit["tree"],
                aln,
                model=fit["fitted_model"],
                rate_mixture=fit["rate_mixture"],
            )
            assert score == pytest.approx(fit["log_likelihood"], abs=1e-7)
            scores.append(score)
    result = run(example, verify_joint_neighbors=True)
    assert result["joint_neighborhood_verified"]
    assert result["log_likelihood"] == pytest.approx(max(scores), abs=1e-5)


def test_joint_audit_gamma(example):
    """Audited gamma neighbors retain their own fitted shape and rescore exactly."""
    rates = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4)
    truth = toytree.tree("((a:.1,b:.15):.12,(c:.12,d:.15):.13,e:.2);")
    model = example[2]
    aln = truth.pcm.simulate_sequence_alignment(
        500, model=model, rate_mixture=rates, seed=37, return_type="alignment"
    )
    result = run(
        (truth, aln, model),
        rate_mixture=rates,
        fit_alpha=True,
        verify_joint_neighbors=True,
        max_cycles=10,
    )
    assert result["joint_audits"] and result["joint_neighborhood_verified"]
    for audit in result["joint_audits"]:
        for fit in audit["fits"]:
            score = toytree.infer.sequence_tree_loglikelihood(
                fit["tree"],
                aln,
                model=fit["fitted_model"],
                rate_mixture=fit["rate_mixture"],
            )
            assert score == pytest.approx(fit["log_likelihood"], abs=1e-7)
            assert len(fit["rate_mixture"].rates) == 4
    assert rates.alpha == 0.7
