#!/usr/bin/env python

import numpy as np
import pandas as pd
import pytest

from toytree.pcm.src.simulation.sim_continuous_mvn import _ou_covariance_full_matrix
from toytree.utils import ToytreeError


class TestContinuousBMSim:
    """Tests univariate and multivariate continuous simulators."""

    @pytest.fixture(autouse=True)
    def _setup_tree(self, make_unittree):
        """Create a reproducible tree for each test."""
        self.tree = make_unittree(ntips=8, treeheight=1.0, seed=123)

    def test_bm_returns_series(self):
        """BM simulation returns a node-indexed Series."""
        out = self.tree.pcm.simulate_continuous_trait("bm", params=1.0, seed=1)
        assert isinstance(out, pd.Series)
        assert out.shape[0] == self.tree.nnodes

    def test_bm_inplace_still_returns_series(self):
        """inplace=True still returns the simulated Series."""
        out = self.tree.pcm.simulate_continuous_trait(
            "bm",
            params=1.0,
            name="x",
            inplace=True,
            seed=2,
        )
        assert isinstance(out, pd.Series)
        assert out.name == "x"
        stored = self.tree.get_node_data("x")
        assert stored.shape[0] == self.tree.nnodes

    def test_tips_only_returns_series(self):
        """tips_only=True returns only tip rows."""
        out = self.tree.pcm.simulate_continuous_trait(
            "bm",
            params=1.0,
            tips_only=True,
            seed=3,
        )
        assert isinstance(out, pd.Series)
        assert out.shape[0] == self.tree.ntips

    def test_ou_alpha_zero_matches_bm_seeded(self):
        """OU with alpha=0 matches BM under identical seed."""
        bm = self.tree.pcm.simulate_continuous_trait("bm", params=1.0, seed=4)
        ou = self.tree.pcm.simulate_continuous_trait("ou", params=(1.0, 0.0), seed=4)
        pd.testing.assert_series_equal(bm, ou)

    def test_eb_r_zero_matches_bm_seeded(self):
        """EB with r=0 matches BM under identical seed."""
        bm = self.tree.pcm.simulate_continuous_trait("bm", params=1.0, seed=5)
        eb = self.tree.pcm.simulate_continuous_trait("eb", params=(1.0, 0.0), seed=5)
        pd.testing.assert_series_equal(bm, eb)

    def test_multivariate_sigma_validation(self):
        """Multivariate BM validates covariance matrix shape and SPD."""
        with pytest.raises(ToytreeError):
            self.tree.pcm.simulate_multivariate_continuous_trait(
                model="bm",
                params=np.array([[1.0, 2.0, 3.0], [2.0, 1.0, 2.0]]),
                seed=7,
            )
        with pytest.raises(ToytreeError):
            self.tree.pcm.simulate_multivariate_continuous_trait(
                model="bm",
                params=np.array([[1.0, 2.0], [0.0, 1.0]]),
                seed=7,
            )

    def test_multivariate_output_shape(self):
        """Multivariate BM returns DataFrame with requested trait names."""
        out = self.tree.pcm.simulate_multivariate_continuous_trait(
            model="bm",
            params=np.array([[1.0, 0.3], [0.3, 2.0]]),
            names=["a", "b"],
            seed=8,
        )
        assert isinstance(out, pd.DataFrame)
        assert out.shape[0] == self.tree.nnodes
        assert list(out.columns) == ["a", "b"]

    def test_multivariate_default_names_are_x_series(self):
        """Default multivariate output names follow the X1, X2, ... pattern."""
        out = self.tree.pcm.simulate_multivariate_continuous_trait(
            model="bm",
            params=np.array([[1.0, 0.3], [0.3, 2.0]]),
            seed=18,
        )
        assert list(out.columns) == ["X1", "X2"]

    def test_multivariate_ou_a_zero_matches_bm_seeded(self):
        """Multivariate OU with zero A matches multivariate BM."""
        rmat = np.array([[1.0, 0.2], [0.2, 1.5]])
        bm = self.tree.pcm.simulate_multivariate_continuous_trait(
            model="bm",
            params=rmat,
            seed=101,
        )
        ou = self.tree.pcm.simulate_multivariate_continuous_trait(
            model="ou",
            params=(rmat, np.zeros((2, 2))),
            seed=101,
        )
        pd.testing.assert_frame_equal(bm, ou)

    def test_multivariate_eb_r_zero_matches_bm_seeded(self):
        """Multivariate EB with r-vector zeros matches multivariate BM."""
        rmat = np.array([[1.0, 0.2], [0.2, 1.5]])
        bm = self.tree.pcm.simulate_multivariate_continuous_trait(
            model="bm",
            params=rmat,
            seed=102,
        )
        eb = self.tree.pcm.simulate_multivariate_continuous_trait(
            model="eb",
            params=(rmat, np.zeros(2)),
            seed=102,
        )
        pd.testing.assert_frame_equal(bm, eb)

    def test_multivariate_bm_regime_params_accept_feature_name(self):
        """Multivariate regime mapping can be supplied via tree feature name."""
        regmap = {
            node.idx: ("fast" if node.idx % 2 == 0 else "slow")
            for node in self.tree
            if not node.is_root()
        }
        tree = self.tree.set_node_data("reg", regmap, inplace=False)
        out = tree.pcm.simulate_multivariate_continuous_trait(
            model="bm",
            params={
                "fast": np.array([[2.0, 0.1], [0.1, 1.0]]),
                "slow": np.array([[0.5, 0.0], [0.0, 0.5]]),
            },
            regime="reg",
            seed=103,
        )
        assert isinstance(out, pd.DataFrame)
        assert out.shape[0] == tree.nnodes

    def test_invalid_bm_params_raise(self):
        """Negative BM sigma2 is rejected."""
        with pytest.raises(ToytreeError):
            self.tree.pcm.simulate_continuous_trait("bm", params=-1.0)

    def test_root_state_scalar_only(self):
        """Univariate root_state must be scalar or None."""
        with pytest.raises(ToytreeError):
            self.tree.pcm.simulate_continuous_trait(
                "bm",
                params=1.0,
                root_state=[0.0, 1.0],
            )
        with pytest.raises(ToytreeError):
            self.tree.pcm.simulate_continuous_trait(
                "bm",
                params=1.0,
                root_state={"t0": 0.0},
            )

    def test_name_default_and_custom(self):
        """Default and custom output names are applied correctly."""
        out_default = self.tree.pcm.simulate_continuous_trait("bm", params=1.0, seed=9)
        assert out_default.name == "X"
        out_custom = self.tree.pcm.simulate_continuous_trait(
            "bm",
            params=1.0,
            name="X",
            seed=9,
        )
        assert out_custom.name == "X"

    def test_tips_only_inplace_sets_internal_nan(self):
        """tips_only + inplace stores tip values and leaves internal as NaN."""
        out = self.tree.pcm.simulate_continuous_trait(
            "bm",
            params=1.0,
            name="X",
            tips_only=True,
            inplace=True,
            seed=10,
        )
        assert out.shape[0] == self.tree.ntips
        stored = self.tree.get_node_data("X")
        assert stored.iloc[self.tree.ntips :].isna().all()

    def test_bm_regime_params_accept_feature_name(self):
        """Univariate BM regime parameters can be keyed by feature labels."""
        regmap = {
            node.idx: ("fast" if node.idx % 2 == 0 else "slow")
            for node in self.tree
            if not node.is_root()
        }
        tree = self.tree.set_node_data("reg", regmap, inplace=False)
        out = tree.pcm.simulate_continuous_trait(
            "bm",
            params={"fast": 2.0, "slow": 0.5},
            regime="reg",
            seed=11,
        )
        assert isinstance(out, pd.Series)
        assert out.shape[0] == tree.nnodes

    def test_bm_regime_params_accept_series_indexed_by_idx(self):
        """Regime labels are accepted as node-indexed Series."""
        reg = pd.Series(index=range(self.tree.nnodes), dtype=object)
        reg[:] = "slow"
        reg.iloc[0] = "fast"
        out = self.tree.pcm.simulate_continuous_trait(
            "bm",
            params={"fast": 2.0, "slow": 0.5},
            regime=reg,
            seed=12,
        )
        assert isinstance(out, pd.Series)

    def test_regime_requires_full_coverage_when_params_is_dict(self):
        """Regime dict params require labels on all non-root nodes."""
        tree = self.tree.set_node_data("reg", {0: "fast"}, inplace=False)
        with pytest.raises(ToytreeError):
            tree.pcm.simulate_continuous_trait(
                "bm",
                params={"fast": 2.0},
                regime="reg",
                seed=14,
            )

    def test_ou_and_eb_regime_params_validation(self):
        """OU/EB validate tuple length and accept regime dict parameter maps."""
        with pytest.raises(ToytreeError):
            self.tree.pcm.simulate_continuous_trait("ou", params=(1.0,), seed=15)
        with pytest.raises(ToytreeError):
            self.tree.pcm.simulate_continuous_trait("eb", params=(1.0,), seed=15)

        tree = self.tree.set_node_data(
            "reg",
            {
                node.idx: ("fast" if node.idx % 2 == 0 else "slow")
                for node in self.tree
                if not node.is_root()
            },
            inplace=False,
        )
        ou = tree.pcm.simulate_continuous_trait(
            "ou",
            params={"fast": (2.0, 0.5), "slow": (1.0, 0.5)},
            regime="reg",
            seed=16,
        )
        eb = tree.pcm.simulate_continuous_trait(
            "eb",
            params={"fast": (2.0, -0.2), "slow": (1.0, -0.2)},
            regime="reg",
            seed=16,
        )
        assert isinstance(ou, pd.Series)
        assert isinstance(eb, pd.Series)

    def test_ou_optimum_follows_root_state(self):
        """Changing OU root_state changes simulated values with fixed seed."""
        out0 = self.tree.pcm.simulate_continuous_trait(
            "ou",
            params=(1.0, 1.0),
            root_state=0.0,
            seed=17,
        )
        out1 = self.tree.pcm.simulate_continuous_trait(
            "ou",
            params=(1.0, 1.0),
            root_state=2.0,
            seed=17,
        )
        assert not np.allclose(out0.values, out1.values)

    def test_zero_diffusion_is_exactly_deterministic(self):
        """Zero diffusion represents a deterministic process, not tiny noise."""
        bm = self.tree.pcm.simulate_continuous_trait(
            "bm", params=0.0, root_state=2.0, seed=17
        )
        assert np.array_equal(bm.to_numpy(), np.full(self.tree.nnodes, 2.0))

        ou = self.tree.pcm.simulate_continuous_trait(
            "ou",
            params=(0.0, 1.5),
            root_state=2.0,
            optimum=5.0,
            seed=17,
        )
        times = self.tree.treenode.height - self.tree.get_node_data("height").to_numpy()
        expected = 5.0 + (2.0 - 5.0) * np.exp(-1.5 * times)
        np.testing.assert_allclose(ou.to_numpy(), expected, atol=1e-14, rtol=1e-14)

    def test_zero_length_branch_copies_parent_exactly(self):
        """A zero-length edge introduces no drift or variance."""
        tree = self.tree.copy()
        child = tree[0]
        child._dist = 0.0
        out = tree.pcm.simulate_continuous_trait("bm", params=2.0, seed=19)
        assert out[child.idx] == out[child.up.idx]

    def test_multivariate_psd_and_zero_covariance_are_supported(self):
        """Singular and zero diffusion matrices retain their exact rank."""
        singular = np.ones((2, 2), dtype=float)
        out = self.tree.pcm.simulate_multivariate_continuous_trait(
            "bm", params=singular, root_states=[1.0, 2.0], seed=20
        )
        np.testing.assert_allclose(out["X1"] - 1.0, out["X2"] - 2.0)

        deterministic = self.tree.pcm.simulate_multivariate_continuous_trait(
            "bm", params=np.zeros((2, 2)), root_states=[1.0, 2.0], seed=20
        )
        expected = np.repeat([[1.0, 2.0]], self.tree.nnodes, axis=0)
        np.testing.assert_array_equal(deterministic.to_numpy(), expected)

    def test_multivariate_ou_optimum_and_stability_validation(self):
        """Multivariate OU supports explicit optima and rejects unstable A."""
        out = self.tree.pcm.simulate_multivariate_continuous_trait(
            "ou",
            params=(np.zeros((2, 2)), np.eye(2)),
            root_states=[0.0, 1.0],
            optimum_states=[2.0, 3.0],
            seed=21,
        )
        times = self.tree.treenode.height - self.tree.get_node_data("height").to_numpy()
        expected = np.column_stack(
            [2.0 - 2.0 * np.exp(-times), 3.0 - 2.0 * np.exp(-times)]
        )
        np.testing.assert_allclose(out.to_numpy(), expected, atol=1e-14, rtol=1e-14)

        with pytest.raises(ToytreeError, match="must be stable"):
            self.tree.pcm.simulate_multivariate_continuous_trait(
                "ou",
                params=(np.eye(2), np.diag([-0.1, 1.0])),
            )

    def test_multivariate_ou_covariance_handles_neutral_dimension(self):
        """The OU covariance integral remains correct when A is singular."""
        cov = _ou_covariance_full_matrix(
            np.eye(2), np.diag([0.0, 1.0]), branch_length=2.0
        )
        expected = np.diag([2.0, -np.expm1(-4.0) / 2.0])
        np.testing.assert_allclose(cov, expected, atol=1e-12, rtol=1e-12)

    def test_seedsequence_and_generator_contract(self):
        """SeedSequence is reproducible and a Generator is consumed in place."""
        seed_a = np.random.SeedSequence(12345)
        seed_b = np.random.SeedSequence(12345)
        a = self.tree.pcm.simulate_continuous_trait("bm", 1.0, seed=seed_a)
        b = self.tree.pcm.simulate_continuous_trait("bm", 1.0, seed=seed_b)
        pd.testing.assert_series_equal(a, b)

        rng = np.random.default_rng(12345)
        first = self.tree.pcm.simulate_continuous_trait("bm", 1.0, seed=rng)
        second = self.tree.pcm.simulate_continuous_trait("bm", 1.0, seed=rng)
        assert not np.array_equal(first.to_numpy(), second.to_numpy())

    def test_strict_boolean_and_seed_validation(self):
        """Shared simulation controls reject ambiguous coercions."""
        with pytest.raises(ToytreeError, match="tips_only must be a bool"):
            self.tree.pcm.simulate_continuous_trait("bm", 1.0, tips_only=1)
        with pytest.raises(ToytreeError, match="seed must be"):
            self.tree.pcm.simulate_continuous_trait("bm", 1.0, seed=True)

    def test_old_kwargs_removed(self):
        """Removed legacy kwargs should raise TypeError."""
        with pytest.raises(TypeError):
            self.tree.pcm.simulate_continuous_trait("bm", sigma2=1.0)  # type: ignore[arg-type]
        with pytest.raises(TypeError):
            self.tree.pcm.simulate_continuous_trait(  # type: ignore[call-arg]
                "bm",
                params=1.0,
                nreplicates=2,
            )


# Additional source-driven tests.


def test_invalid_model_raises_toytree_error(make_unittree):
    """Unknown model labels are rejected."""
    tree = make_unittree(ntips=8, treeheight=1.0, seed=123)
    with pytest.raises(ToytreeError, match="model must be one of"):
        tree.pcm.simulate_continuous_trait("xyz", params=1.0)


def test_blank_name_raises_toytree_error(make_unittree):
    """Blank output trait names are rejected."""
    tree = make_unittree(ntips=8, treeheight=1.0, seed=123)
    with pytest.raises(ToytreeError, match="name must be a non-empty string"):
        tree.pcm.simulate_continuous_trait("bm", params=1.0, name="  ")


def test_regime_dict_params_require_regime_arg(make_unittree):
    """Dict-valued params require regime labels to be provided."""
    tree = make_unittree(ntips=8, treeheight=1.0, seed=123)
    with pytest.raises(ToytreeError, match="regime is required"):
        tree.pcm.simulate_continuous_trait(
            "bm",
            params={"fast": 2.0, "slow": 0.5},
        )


def test_eb_nonfinite_r_rejected(make_unittree):
    """EB validates that r is finite."""
    tree = make_unittree(ntips=8, treeheight=1.0, seed=123)
    with pytest.raises(ToytreeError, match="finite r"):
        tree.pcm.simulate_continuous_trait("eb", params=(1.0, np.inf))


@pytest.mark.parametrize("alpha,root", [(0.0, 3.0), (1e-18, 0.0), (1e-15, 0.0)])
def test_ou_tiny_attraction_large_optimum_preserves_drift(alpha, root):
    """Check OU means against high-precision arithmetic near the BM boundary."""
    from decimal import Decimal, localcontext

    import toytree

    tree = toytree.tree("(a:1,b:2);")
    values = tree.pcm.simulate_continuous_trait(
        "OU", params=(0.0, alpha), root_state=root, optimum=1e18, seed=1
    )
    expected = []
    with localcontext() as context:
        context.prec = 60
        optimum = Decimal("1e18")
        for node in tree[:-1]:
            decay = (-Decimal(str(alpha)) * Decimal(str(node.dist))).exp()
            expected.append(float(optimum + (Decimal(str(root)) - optimum) * decay))
    np.testing.assert_allclose(
        values.iloc[: tree.ntips], expected, rtol=2e-15, atol=1e-15
    )


@pytest.mark.parametrize("alpha", [0.0, 1e-18, 1e-12])
def test_multivariate_ou_large_optimum_preserves_small_drift(alpha):
    """Check deterministic OU means against high-precision exponential decay."""
    from decimal import Decimal, localcontext

    import toytree

    tree = toytree.tree("(a:0.25,b:1.5);")
    root = np.array([1.0, -2.0])
    optimum = np.array([1e18, -2e18])
    attraction = np.diag([alpha, alpha * 2])
    simulated = tree.pcm.simulate_multivariate_continuous_trait(
        "ou",
        params=(np.zeros((2, 2)), attraction),
        root_states=root,
        optimum_states=optimum,
        seed=2,
    )
    expected = []
    with localcontext() as context:
        context.prec = 70
        for node in tree:
            values = []
            for index in range(2):
                decay = (
                    -Decimal(str(attraction[index, index]))
                    * Decimal(str(node.dist if node.up else 0))
                ).exp()
                theta, start = Decimal(str(optimum[index])), Decimal(str(root[index]))
                values.append(float(theta + (start - theta) * decay))
            expected.append(values)
    np.testing.assert_allclose(simulated, expected, rtol=1e-13, atol=1e-13)


def test_multivariate_ou_nonsymmetric_neutral_selection_affine_mean():
    """A nilpotent nonnormal A has an exact linear solution with no subtraction."""
    import toytree

    tree = toytree.tree("(a:0.25,b:1.5);")
    root, optimum = np.array([1.0, -2.0]), np.array([1e18, 2e18])
    attraction = np.array([[0.0, 1e-18], [0.0, 0.0]])
    simulated = tree.pcm.simulate_multivariate_continuous_trait(
        "ou",
        params=(np.zeros((2, 2)), attraction),
        root_states=root,
        optimum_states=optimum,
        seed=2,
    )
    expected = [
        root + node.dist * (attraction @ optimum - attraction @ root)
        for node in tree[: tree.ntips]
    ]
    np.testing.assert_allclose(
        simulated.iloc[: tree.ntips], expected, atol=1e-13, rtol=1e-13
    )
    np.testing.assert_array_equal(simulated.iloc[-1], root)
