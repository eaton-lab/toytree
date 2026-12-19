"""Independent derivative convergence and classified joint-fit failures."""

import numpy as np
import pytest
from scipy.optimize import OptimizeResult

from toytree.infer.src.likelihood import _sequence_parameters as module
from toytree.infer.src._shared._sequence_verification import adaptive_derivative
from toytree.utils import ToytreeError


@pytest.mark.parametrize("value", [0.0, 1e-10, 0.00245, 0.5, 1 - 1e-10, 1.0])
def test_feasible_stencils(value):
    """Second-order differences stay inside bounds, including near boundaries."""

    def objective(x, jac=False):
        assert 0 <= x[0] <= 1
        return x[0] ** 3 + 2 * x[0]

    values = np.array([value])
    result = adaptive_derivative(
        objective, values, 0, [(0.0, 1.0)], 1e-5, objective(values)
    )
    assert result["converged"]
    assert result["estimate"] == pytest.approx(3 * value**2 + 2, abs=1e-6)
    assert result["evaluations"] <= 18


def test_short_branch_refinement():
    """A short-scale likelihood needs refinement beyond the old fixed step."""
    x0 = 0.0024515

    def objective(x, jac=False):
        return -0.01 * np.log(x[0]) + 0.01 / x0 * (x[0] - x0)

    x = np.array([x0])
    old = module.numerical_score(objective, x, 0, [(0.0, 10.0)], 5e-5)
    result = adaptive_derivative(objective, x, 0, [(0.0, 10.0)], 1e-5, objective(x))
    assert abs(old) > 1e-5
    assert result["converged"] and abs(result["estimate"]) < 1e-6
    assert result["refinements"] > 2


def test_cancellation_is_not_derivative_evidence():
    """Rounded identical objectives cannot falsely verify an arbitrary gradient."""

    def objective(x, jac=False):
        return 1e12 + x[0] ** 2

    x = np.array([0.2])
    result = adaptive_derivative(objective, x, 0, [(0.0, 1.0)], 1e-5, objective(x))
    assert not result["converged"]
    assert result["roundoff_estimate"] > result["convergence_tolerance"]


@pytest.mark.parametrize("coordinate", [0.0, 1e-12, 2.0, -5.0])
def test_transformed_coordinates(coordinate):
    """Positive/negative log coordinates are differentiated in their own units."""

    def objective(x, jac=False):
        return np.exp(x[0]) + np.logaddexp(0.0, x[0])

    x = np.array([coordinate])
    result = adaptive_derivative(objective, x, 0, [(-10.0, 10.0)], 1e-5, objective(x))
    expected = np.exp(coordinate) + 1 / (1 + np.exp(-coordinate))
    assert result["converged"]
    assert result["estimate"] == pytest.approx(expected, abs=1e-6)


def fixed_solver(monkeypatch, x, success=True, cached_gradient=0.0):
    """Inject an endpoint in original units, after any solver coordinate scaling."""
    calls = []

    def solve(fun, start, **kwargs):
        calls.append(kwargs["method"])
        return OptimizeResult(
            x=np.array([x]),
            fun=0.0,
            jac=np.array([cached_gradient]),
            success=success,
            message="injected endpoint",
            nit=1,
            nfev=1,
        )

    monkeypatch.setattr(module, "_joint_minimize", solve)
    return calls


@pytest.mark.parametrize(
    "failure",
    [
        "gradient",
        "stationarity",
        "flat",
        "worse",
        "nonfinite",
        "solver",
        "cancellation",
    ],
)
def test_classified_rejection(monkeypatch, failure):
    """Specific reasons survive failed starts, without relaxing acceptance."""
    endpoint = 1.0 if failure == "stationarity" else 0.5
    fixed_solver(monkeypatch, endpoint, success=failure != "solver")

    def objective(x, jac=True):
        value, score = (x[0] - 0.5) ** 2, 2 * (x[0] - 0.5)
        if failure == "gradient":
            score += 0.1
        if failure == "flat":
            value, score = 1.0, 0.0
        if failure == "nonfinite":
            score = np.nan
        if failure == "cancellation":
            value += 1e12
        return (value, np.array([score])) if jac else value

    with pytest.raises(ToytreeError) as caught:
        module.joint_fit(
            objective,
            [np.array([0.5])],
            [(0.0, 2.0)],
            -1 if failure == "worse" else 2e12,
            1,
            5,
            1e-6,
        )
    diagnostics = caught.value.diagnostics
    record = diagnostics["attempts"][0]
    reason = dict(
        gradient="derivative_disagreement",
        stationarity="projected_gradient_violation",
        flat="all_branch_lengths_flat",
        worse="worse_than_input",
        nonfinite="nonfinite_result",
        solver="optimizer_nonconvergence",
        cancellation="numerical_derivative_unresolved",
    )[failure]
    assert reason in record["reasons"]
    assert not record["accepted"]
    assert diagnostics["objective_evaluations"] > 0
    if record["verification"]:
        assert record["verification"]["coordinates"][0]["kind"] == "branch_length"


def test_fresh_gradient_controls_fallback(monkeypatch):
    """A stale solver gradient cannot trigger fallback or certify a bad optimum."""
    calls = fixed_solver(monkeypatch, 0.5, cached_gradient=999.0)

    def objective(x, jac=True):
        value = (x[0] - 0.5) ** 2
        return (value, np.array([2 * (x[0] - 0.5)])) if jac else value

    fit, *_ = module.joint_fit(
        objective, [np.array([0.1])], [(0.0, 1.0)], 1.0, 1, 5, 1e-6
    )
    assert calls == ["L-BFGS-B"]
    assert fit.verification["passed"]
    assert fit.attempts[0]["accepted"]
    assert fit.verification["optimality_tolerance"] == 1e-5


def test_joint_search_preserves_failure_diagnostics(monkeypatch):
    """Later failures retain diagnostics without changing fallback or budgets."""
    import toytree
    from toytree.infer.src.search import sequence_joint_search as search

    tree = toytree.tree("((a:.1,b:.15):.12,(c:.12,d:.15):.13,e:.2);")
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    aln = tree.pcm.simulate_sequence_alignment(
        100, model=model, seed=37, return_type="alignment"
    )
    original = search.fit_sequence_tree
    count = 0
    payload = {"attempts": [{"reasons": ["derivative_disagreement"]}]}

    def fail(*args, **kwargs):
        nonlocal count
        count += 1
        if count == 2:
            error = ToytreeError("classified injected failure")
            error.diagnostics = payload
            raise error
        return original(*args, **kwargs)

    monkeypatch.setattr(search, "fit_sequence_tree", fail)
    with pytest.warns(RuntimeWarning):
        result = search.search_sequence_tree_joint(
            tree, aln, model=model, fit_parameters=("kappa",), max_rounds=1, full=True
        )
    record = result["failure_diagnostics"][0]
    assert record["stage"] == "parameters" and record["diagnostics"] == payload
    assert record["diagnostics"] is not payload
    assert result["stop_reason"] == "numerical_failure"
    assert result["full_refits"] == result["history"].full_refits.sum()
    actual = toytree.infer.sequence_tree_loglikelihood(
        result["tree"],
        aln,
        model=result["fitted_model"],
        rate_mixture=result["rate_mixture"],
    )
    assert actual == pytest.approx(result["log_likelihood"], abs=1e-7)
