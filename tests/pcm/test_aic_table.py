"""Sample-size inference and independent model-comparison calculations."""

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src._shared.aic_table import PCMModelResult
from toytree.utils import ToytreeError


def result(name="small", ll=-10.0, k=1, nobs=10):
    fit = PCMModelResult(name, ll, k)
    fit.nobs = nobs
    return fit


def test_inferred_aicc_matches_analytic_values_and_explicit_count():
    fits = [result(), result("large", -8.0, 2)]
    inferred = toytree.pcm.aic_table(fits)
    explicit = toytree.pcm.aic_table(fits, nobs=10)
    pd.testing.assert_frame_equal(inferred, explicit)
    rows = inferred.set_index("model").loc[["small", "large"]]
    expected_aic = np.array([22.0, 20.0])
    expected_aicc = expected_aic + np.array([4 / 8, 12 / 7])
    expected_weights = np.exp(-0.5 * (expected_aicc - expected_aicc.min()))
    expected_weights /= expected_weights.sum()
    np.testing.assert_allclose(rows.AIC, expected_aic)
    np.testing.assert_allclose(rows.AICc, expected_aicc)
    np.testing.assert_allclose(rows.weight_AICc, expected_weights)
    assert (rows.rank_by == "AIC").all()


def test_inference_preserves_requested_ranking():
    fits = [result(), result("large", -8.8, 2)]
    assert toytree.pcm.aic_table(fits).iloc[0].model == "large"
    table = toytree.pcm.aic_table(fits, rank_by="AICc")
    assert table.iloc[0].model == "small"
    np.testing.assert_allclose(table.weight, table.weight_AICc)


@pytest.mark.parametrize("unknown", [None, 0, np.int64(0), "absent"])
def test_missing_sample_size_keeps_aic_only(unknown):
    fit = result(nobs=unknown)
    if unknown == "absent":
        del fit.nobs
    fits = [result(), fit]
    assert "AICc" not in toytree.pcm.aic_table(fits)
    with pytest.raises(ValueError, match="requires nobs"):
        toytree.pcm.aic_table(fits, rank_by="AICc")
    assert (toytree.pcm.aic_table(fits, nobs=10).nobs == 10).all()


@pytest.mark.parametrize("include_unknown", [False, True])
def test_conflicting_counts_rejected_unless_explicitly_overridden(include_unknown):
    fits = [result(nobs=10), result(nobs=11)]
    if include_unknown:
        fits.append(result(nobs=None))
    with pytest.raises(ValueError, match="different stored nobs"):
        toytree.pcm.aic_table(fits)
    assert (toytree.pcm.aic_table(fits, nobs=12).nobs == 12).all()


@pytest.mark.parametrize("count", [True, False, np.bool_(False), -1, 10.0, np.nan, "10"])
def test_invalid_stored_counts_rejected(count):
    with pytest.raises(ToytreeError, match="positive integer"):
        toytree.pcm.aic_table([result(nobs=count)])


def test_numpy_integer_counts_supported():
    assert toytree.pcm.aic_table([result(nobs=np.int64(10))]).iloc[0].nobs == 10


def test_empty_collection_rejected():
    with pytest.raises(ValueError, match="at least one"):
        toytree.pcm.aic_table([])


def test_inferred_counts_preserve_undefined_aicc_and_failed_fit_weights():
    good = result(nobs=3)
    bad = result("failed", 100.0, 1, 3)
    bad.converged = False
    undefined = result("too_many_parameters", -12.0, 2, 3)
    impossible = result("impossible", -np.inf, 1, 3)
    table = toytree.pcm.aic_table([good, bad, undefined, impossible]).set_index("model")
    assert table.loc["small", "AICc"] == 26.0
    assert np.isinf(table.loc["too_many_parameters", "AICc"])
    assert not table.loc["too_many_parameters", "AICc_defined"]
    assert table.loc["small", "weight_AICc"] == 1.0
    assert (table.loc[["failed", "too_many_parameters", "impossible"], "weight_AICc"] == 0).all()
    assert (table.loc[["failed", "impossible"], "weight_AIC"] == 0).all()


def test_discrete_count_includes_observed_internal_nodes_and_excludes_missing_tips():
    tree = toytree.rtree.unittree(6, seed=7)
    data = pd.Series([0, 1, 0, 1, np.nan, np.nan, 0], index=range(7))
    fit = tree.pcm.fit_discrete_ctmc(
        data, nstates=2, model="ER", state_labels=[0, 1], fixed_rates=[[0, 1], [1, 0]],
    )
    assert fit.nobs == 5
    table = toytree.pcm.aic_table([fit], rank_by="AICc")
    assert table.iloc[0].nobs == 5
    assert table.iloc[0].AICc_defined
    assert table.iloc[0].AICc == pytest.approx(-2 * fit.log_likelihood)
