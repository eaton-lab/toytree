"""Explicit latent-state updates for nonlinear population/assay regression.

No Gaussian marginalization of nonlinear predictors, covariance jitter, or
minimum latent regime occupancy. All densities use tip-major state ordering.
"""

from itertools import product

import numpy as np
from scipy.linalg import cho_solve, solve_triangular
from scipy.special import expit, gammaln, log_ndtr, logsumexp, multigammaln
from scipy.stats import truncnorm

from ._pgls_gaussian import covariance_kernel
from .pgls_curve import curve_values

LOG2PI = np.log(2 * np.pi)


def normal_interval_logmass(lower, upper):
    """Stable log P(lower < standard normal < upper), including tail intervals."""
    if lower >= upper:
        return -np.inf
    a, b = (
        (log_ndtr(-lower), log_ndtr(-upper))
        if lower > 0
        else (log_ndtr(upper), log_ndtr(lower))
    )
    return a + np.log(-np.expm1(b - a))


def elliptical_slice(current, mean, chol, likelihood, rng, max_steps=1000):
    """Murray, Adams & MacKay (2010), Gaussian-prior elliptical slice update."""
    centered = (current - mean).ravel()
    direction = chol @ rng.normal(size=centered.size)
    value = likelihood(current)
    if not np.isfinite(value):
        raise RuntimeError("Nonfinite current elliptical-slice density.")
    height = value + np.log(rng.uniform())
    angle = rng.uniform(0, 2 * np.pi)
    lower, upper = angle - 2 * np.pi, angle
    for _ in range(max_steps):
        candidate = mean + (
            centered * np.cos(angle) + direction * np.sin(angle)
        ).reshape(current.shape)
        value = likelihood(candidate)
        if np.isfinite(value) and value >= height:
            return candidate
        if angle < 0:
            lower = angle
        else:
            upper = angle
        angle = rng.uniform(lower, upper)
    raise RuntimeError("Elliptical slice bracket exhausted; chain stopped.")


def scalar_slice(current, target, rng, width=1.0, max_steps=1000):
    """Fixed-width stepping-out slice, randomized finite expansion budget."""
    value = target(current)
    if not np.isfinite(value):
        raise RuntimeError("Nonfinite current scalar-slice density.")
    height = value + np.log(rng.uniform())
    lower = current - rng.uniform() * width
    upper = lower + width
    left = int(rng.integers(0, 100))
    right = 99 - left
    while left and target(lower) > height:
        lower -= width
        left -= 1
    while right and target(upper) > height:
        upper += width
        right -= 1
    for _ in range(max_steps):
        candidate = rng.uniform(lower, upper)
        value = target(candidate)
        if np.isfinite(value) and value >= height:
            return candidate
        if candidate < current:
            lower = candidate
        else:
            upper = candidate
    raise RuntimeError("Scalar slice bracket exhausted; chain stopped.")


def precision_draw(precision, rhs, rng):
    L = np.linalg.cholesky(precision)
    mean = cho_solve((L, True), rhs)
    return mean + solve_triangular(L.T, rng.normal(size=len(rhs)), lower=False)


class LatentCurveSampler:
    """Use the affine adapter ONLY for shared priors and observation parameters."""

    def __init__(self, adapter, shape, cutoffs, cutoff_bounds, width_prior):
        self.adapter = adapter
        self.data = adapter.data
        self.n, self.p, self.q, self.f = adapter.n, adapter.p, adapter.q, adapter.f
        self.shape, self.cutoffs = shape, cutoffs
        self.bounds, self.width_prior = cutoff_bounds, width_prior
        self.kz = covariance_kernel(self.data.kernel, adapter.predictor_lambda)
        self.iz = np.array(
            [i * (self.p + self.q) + j for i in range(self.n) for j in range(self.p)]
        )
        self.iy = np.array(
            [
                i * (self.p + self.q) + self.p + j
                for i in range(self.n)
                for j in range(self.q)
            ]
        )

    def decode(self, state):
        """NumPy equivalent of the existing proper-prior adapter (tested against it)."""
        a = self.adapter
        prior = 0.0
        out = {}

        def normal(value, scale):
            return -0.5 * np.sum((value / scale) ** 2) - np.size(value) * (
                np.log(scale) + 0.5 * LOG2PI
            )

        for key, scale in [("beta", "beta_scale"), ("predictor_mean", "mean_scale")]:
            out[key] = a.fixed[key] if key in a.fixed else state[key]
            if key not in a.fixed:
                prior += normal(out[key], a.priors[scale])

        def covariance(key, dim, scale, correlated=True):
            logsd = state[key + "_log_sd"]
            sd = np.exp(logsd)
            lp = normal(sd, scale) + dim * np.log(2) + logsd.sum()
            L = np.eye(dim)
            if dim > 1 and correlated:
                raw = state[key + "_corr"]
                r = np.tanh(raw)
                offset = 0
                for i in range(1, dim):
                    remaining = 1.0
                    for j in range(i):
                        L[i, j] = r[offset] * remaining
                        remaining *= np.sqrt(1 - r[offset] ** 2)
                        offset += 1
                    L[i, i] = remaining
                eta = a.priors["lkj_eta"]
                dm1 = dim - 1
                alpha = eta + 0.5 * dm1
                normalization = (
                    0.5 * dm1 * np.log(np.pi)
                    + multigammaln(alpha - 0.5, dm1)
                    - gammaln(alpha) * dm1
                )
                order = 2 * (eta - 1) + dim - np.arange(2, dim + 1)
                lp += np.sum(order * np.log(L.diagonal()[1:])) - normalization
                cum = 1 - np.cumsum(L * L, axis=1)
                lp += 0.5 * np.log(cum[np.tril_indices(dim, -2)]).sum()
                lp += -2 * np.sum(raw + np.logaddexp(0, -2 * raw) - np.log(2))
            return sd, L @ L.T, lp

        for key, dim in [("predictor", self.p), ("residual", self.q)]:
            if key + "_cov" in a.fixed:
                out[key + "_cov"] = a.fixed[key + "_cov"]
            else:
                sd, corr, lp = covariance(key, dim, a.priors[key + "_scale"])
                out[key + "_cov"] = sd[:, None] * corr * sd
                prior += lp
        if a.lambda_ is None:
            raw = state["lambda_logit"]
            lo, hi = a.bounds
            out["lambda"] = np.asarray(lo + (hi - lo) * expit(raw))
            prior += -np.logaddexp(0, -raw) - np.logaddexp(0, raw)
        else:
            out["lambda"] = np.asarray(a.lambda_)
        out["within_cov"] = {}
        for assay, key in a.assay_keys.items():
            spec = self.data.assays[assay]
            dim = len(spec["traits"])
            sd, corr, lp = covariance(
                key, dim, a.priors["within_scale"], spec["covariance"] == "correlated"
            )
            prior += lp
            if spec["pooling"] > 0:
                dev = state[key + "_deviation"]
                prior += normal(dev, 1.0)
                sd = sd * np.exp(spec["pooling"] * dev)
            else:
                sd = np.broadcast_to(sd, (self.n, dim))
            out["within_cov"][assay] = sd[:, :, None] * corr * sd[:, None, :]
        return out, float(prior)

    def cache(self, state):
        out, prior = self.decode(state)
        # Cache only the most recent independent covariance factors. No rounding
        # of parameters and no cross-chain cache of mutable state.
        if not hasattr(self, "_factor_cache"):
            self._factor_cache = {}

        def factor(key, value):
            old = self._factor_cache.get(key)
            if old is not None and np.array_equal(old[0], value):
                return old[1:]
            L = np.linalg.cholesky(value)
            Q = cho_solve((L, True), np.eye(len(value)))
            self._factor_cache[key] = (value.copy(), L, Q)
            return L, Q

        Lz, Qz = factor("z", np.kron(self.kz, out["predictor_cov"]))
        Ly, Qy = factor(
            "y",
            np.kron(
                covariance_kernel(self.data.kernel, out["lambda"]), out["residual_cov"]
            ),
        )
        d = self.p + self.q
        if not hasattr(self, "_group_batches"):
            batches = {}
            offset = 0
            for g in self.data.groups:
                key = (g["assay"], tuple(g["local"]))
                batches.setdefault(key, []).append(
                    (g, self.data.values[offset : offset + len(g["traits"])])
                )
                offset += len(g["traits"])
            self._group_batches = []
            for (assay, local), groups in batches.items():
                gs, values = zip(*groups)
                self._group_batches.append(
                    dict(
                        assay=assay,
                        local=np.array(local),
                        tips=np.array([g["tip"] for g in gs]),
                        idx=np.array([g["tip"] * d + g["traits"] for g in gs]),
                        values=np.array(values),
                        counts=np.array([g["count"] for g in gs]),
                        scatter=np.array([g["scatter"] for g in gs]),
                        known=np.array([g["known_error"] for g in gs])
                        if self.data.mode == "summary"
                        else None,
                    )
                )
        signature = tuple((k, v.tobytes()) for k, v in out["within_cov"].items())
        old = getattr(self, "_obs_cache", None)
        if old is not None and old[0] == signature:
            P, h, constant = old[1:]
        else:
            P = np.zeros((self.n * d, self.n * d))
            h = np.zeros(self.n * d)
            constant = 0.0
            for g in self._group_batches:
                local = g["local"]
                idx = g["idx"]
                v = g["values"]
                count = g["counts"]
                R = (
                    g["known"]
                    if g["known"] is not None
                    else out["within_cov"][g["assay"]][g["tips"]][
                        :, local[:, None], local
                    ]
                )
                L = np.linalg.cholesky(R)
                precision = np.linalg.inv(R)
                np.add.at(
                    P,
                    (idx[:, :, None], idx[:, None, :]),
                    count[:, None, None] * precision,
                )
                np.add.at(
                    h, idx, count[:, None] * np.einsum("bij,bj->bi", precision, v)
                )
                constant -= 0.5 * np.sum(
                    count
                    * (
                        len(local) * LOG2PI
                        + 2 * np.log(np.diagonal(L, axis1=1, axis2=2)).sum(1)
                    )
                    + count * np.einsum("bi,bij,bj->b", v, precision, v)
                )
                if g["known"] is None:
                    constant -= 0.5 * np.einsum("bij,bji->", precision, g["scatter"])
            self._obs_cache = (signature, P, h, constant)
        return dict(
            out=out,
            prior=prior,
            Lz=Lz,
            Qz=Qz,
            Qy=Qy,
            P=P,
            h=h,
            obs_constant=constant,
            process_constant=-0.5
            * (
                self.n * d * LOG2PI
                + 2 * np.log(Lz.diagonal()).sum()
                + 2 * np.log(Ly.diagonal()).sum()
            ),
        )

    def designs(self, Z, tau, widths):
        # Coefficient order matches the affine model: fixed, focal, nuisance.
        drivers = curve_values(Z[:, 0], self.shape, tau, widths, self.q)
        x = np.repeat(
            np.column_stack([self.data.design, Z])[:, None, :], self.q, axis=1
        )
        x[:, :, self.f] = drivers
        return x

    def mean(self, Z, beta, tau, widths):
        return np.einsum("njp,pj->nj", self.designs(Z, tau, widths), beta)

    def response_loglik(self, Z, Y, cache, tau, widths):
        e = (Y - self.mean(Z, cache["out"]["beta"], tau, widths)).ravel()
        return -0.5 * e @ cache["Qy"] @ e

    def observation_loglik(self, Z, Y, cache):
        W = np.column_stack([Z, Y]).ravel()
        return -0.5 * W @ cache["P"] @ W + cache["h"] @ W + cache["obs_constant"]

    def log_density(self, Z, Y, cache, tau, widths):
        e = (Z - cache["out"]["predictor_mean"]).ravel()
        return (
            cache["prior"]
            + cache["process_constant"]
            - 0.5 * e @ cache["Qz"] @ e
            + self.response_loglik(Z, Y, cache, tau, widths)
            + self.observation_loglik(Z, Y, cache)
        )

    def update_y(self, Z, Y, cache, tau, widths, rng):
        P, h = cache["P"], cache["h"]
        Q = cache["Qy"] + P[np.ix_(self.iy, self.iy)]
        rhs = (
            cache["Qy"] @ self.mean(Z, cache["out"]["beta"], tau, widths).ravel()
            + h[self.iy]
            - P[np.ix_(self.iy, self.iz)] @ Z.ravel()
        )
        return precision_draw(Q, rhs, rng).reshape(self.n, self.q)

    def update_beta(self, Z, Y, state, cache, tau, widths, rng):
        x = self.designs(Z, tau, widths)
        D = np.zeros((self.n, self.q, self.f + self.p, self.q))
        for j in range(self.q):
            D[:, j, :, j] = x[:, j]
        D = D.reshape(self.n * self.q, -1)
        Q = (
            D.T @ cache["Qy"] @ D
            + np.eye(D.shape[1]) / self.adapter.priors["beta_scale"] ** 2
        )
        beta = precision_draw(Q, D.T @ cache["Qy"] @ Y.ravel(), rng).reshape(
            self.f + self.p, self.q
        )
        state["beta"] = beta
        # Only beta and its prior change; preserve costly covariance calculations.
        out, prior = self.decode(state)
        cache = {**cache, "out": out, "prior": prior}
        return cache

    def step_predictors(self, Z, Y, cache, tau, widths, rng):
        """Exact univariate truncated-normal mixture conditional on other states."""
        P, h = cache["P"], cache["h"]
        Q = cache["Qz"] + P[np.ix_(self.iz, self.iz)]
        rhs = (
            cache["Qz"] @ np.tile(cache["out"]["predictor_mean"], self.n)
            + h[self.iz]
            - P[np.ix_(self.iz, self.iy)] @ Y.ravel()
        )
        breaks = np.r_[-np.inf, np.unique(tau), np.inf]
        for i in rng.permutation(self.n):
            idx = i * self.p
            v = Z.ravel()
            sd = np.sqrt(1 / Q[idx, idx])
            mu = (rhs[idx] - Q[idx] @ v + Q[idx, idx] * v[idx]) / Q[idx, idx]
            weights = []
            for lo, hi in zip(breaks[:-1], breaks[1:]):
                trial = Z.copy()
                trial[i, 0] = (
                    hi - 1
                    if np.isneginf(lo)
                    else lo + 1
                    if np.isposinf(hi)
                    else lo + (hi - lo) / 2
                )
                weights.append(
                    normal_interval_logmass((lo - mu) / sd, (hi - mu) / sd)
                    + self.response_loglik(trial, Y, cache, tau, widths)
                )
            weights = np.array(weights)
            j = rng.choice(len(weights), p=np.exp(weights - logsumexp(weights)))
            Z[i, 0] = truncnorm.rvs(
                (breaks[j] - mu) / sd,
                (breaks[j + 1] - mu) / sd,
                loc=mu,
                scale=sd,
                random_state=rng,
            )
        return Z

    def cutoff_weights(self, Z, Y, cache, widths):
        """Exact interval masses including empty outer regimes and prior widths."""
        lo, hi = self.bounds
        breaks = np.unique(np.r_[lo, Z[(Z[:, 0] > lo) & (Z[:, 0] < hi), 0], hi])
        mid = breaks[:-1] + np.diff(breaks) / 2
        mass = np.diff(breaks) / (hi - lo)
        k = 1 if self.cutoffs == "shared" else self.q
        indices = np.array(list(product(range(len(mid)), repeat=k)))
        # Batch means permit a BLAS quadratic without losing response covariance.
        tau = mid[indices]
        indicator = (Z[None, :, 0, None] > tau[:, None, :]).astype(float)
        baseline = self.data.design @ cache["out"]["beta"][: self.f]
        if self.p > 1:
            baseline += Z[:, 1:] @ cache["out"]["beta"][self.f + 1 :]
        errors = (
            Y[None, :, :]
            - baseline[None, :, :]
            - indicator * cache["out"]["beta"][self.f]
        ).reshape(len(indices), -1)
        ll = -0.5 * np.einsum("bi,ij,bj->b", errors, cache["Qy"], errors, optimize=True)
        logweights = ll + np.log(mass[indices]).sum(axis=1)
        return breaks, indices, logweights - logsumexp(logweights)

    def initialize(self, rng):
        state = self.adapter.initialize(rng)
        cache = self.cache(state)
        Z = np.tile(cache["out"]["predictor_mean"], (self.n, 1)) + (
            cache["Lz"] @ rng.normal(size=self.n * self.p)
        ).reshape(self.n, self.p)
        # Observation-informed initial states; no observations are treated as exact.
        for j in range(self.p):
            for i in range(self.n):
                v = self.data.values[
                    (self.data.obs_tip == i) & (self.data.obs_trait == j)
                ]
                if len(v):
                    Z[i, j] = v.mean() + rng.normal(0, 0.1)
        tau = np.full(1 if self.cutoffs == "shared" else self.q, np.nan)
        if self.shape != "linear":
            tau = rng.uniform(*self.bounds, size=len(tau))
        widths = np.full(self.q, np.nan)
        if self.shape == "sigmoid":
            widths = rng.lognormal(*self.width_prior, size=self.q)
        Y = self.mean(Z, cache["out"]["beta"], tau, widths)
        Y = self.update_y(Z, Y, cache, tau, widths, rng)
        return dict(state=state, Z=Z, Y=Y, tau=tau, widths=widths)

    def sweep(self, current, rng):
        state, Z, Y, tau, widths = (
            current[k] for k in ("state", "Z", "Y", "tau", "widths")
        )
        cache = self.cache(state)
        Y = self.update_y(Z, Y, cache, tau, widths, rng)
        if "beta" in state:
            cache = self.update_beta(Z, Y, state, cache, tau, widths, rng)
        if self.shape == "step":
            Z = self.step_predictors(Z, Y, cache, tau, widths, rng)
        # Combine the Gaussian predictor process and observation density exactly.
        # Conditioning on Y here concerns SAME-SPECIMEN assay noise only; the
        # nonlinear response-process likelihood remains outside the Gaussian base.
        P, h = cache["P"], cache["h"]
        Q = cache["Qz"] + P[np.ix_(self.iz, self.iz)]
        rhs = (
            cache["Qz"] @ np.tile(cache["out"]["predictor_mean"], self.n)
            + h[self.iz]
            - P[np.ix_(self.iz, self.iy)] @ Y.ravel()
        )
        if self.shape == "linear":
            D = np.kron(np.eye(self.n), cache["out"]["beta"][self.f :].T)
            Qfull = Q + D.T @ cache["Qy"] @ D
            residual = (Y - self.data.design @ cache["out"]["beta"][: self.f]).ravel()
            Z = precision_draw(Qfull, rhs + D.T @ cache["Qy"] @ residual, rng).reshape(
                Z.shape
            )
        else:
            L = np.linalg.cholesky(Q)
            base_mean = cho_solve((L, True), rhs).reshape(Z.shape)
            factor = solve_triangular(L.T, np.eye(len(Q)), lower=False)
            if self.shape == "sigmoid":
                # Conditional Gaussian-prior blocks avoid a small global angle
                # being the only route for movement of an individual population.
                for tip in rng.permutation(self.n):
                    indices = np.arange(tip * self.p, (tip + 1) * self.p)
                    QB = Q[np.ix_(indices, indices)]
                    LB = np.linalg.cholesky(QB)
                    local_mean = Z[tip] - cho_solve(
                        (LB, True), Q[indices] @ (Z - base_mean).ravel()
                    )
                    local_factor = solve_triangular(LB.T, np.eye(self.p), lower=False)

                    def likelihood(value):
                        trial = Z.copy()
                        trial[tip] = value
                        return self.response_loglik(trial, Y, cache, tau, widths)

                    Z[tip] = elliptical_slice(
                        Z[tip], local_mean, local_factor, likelihood, rng
                    )
            # A global move complements local moves and changes allocations jointly.
            Z = elliptical_slice(
                Z,
                base_mean,
                factor,
                lambda z: self.response_loglik(z, Y, cache, tau, widths),
                rng,
            )
        if self.shape == "step":
            breaks, indices, logweights = self.cutoff_weights(Z, Y, cache, widths)
            idx = indices[rng.choice(len(indices), p=np.exp(logweights))]
            tau = rng.uniform(breaks[idx], breaks[idx + 1])
        elif self.shape == "sigmoid":
            for j in range(len(tau)):

                def target(v):
                    if not self.bounds[0] < v < self.bounds[1]:
                        return -np.inf
                    t = tau.copy()
                    t[j] = v
                    return self.response_loglik(Z, Y, cache, t, widths)

                tau[j] = scalar_slice(
                    tau[j], target, rng, width=(self.bounds[1] - self.bounds[0]) / 4
                )
            for j in range(self.q):

                def target(v):
                    w = widths.copy()
                    w[j] = np.exp(v)
                    return (
                        self.response_loglik(Z, Y, cache, tau, w)
                        - 0.5 * ((v - self.width_prior[0]) / self.width_prior[1]) ** 2
                    )

                widths[j] = np.exp(scalar_slice(np.log(widths[j]), target, rng))
        # No adaptation after warmup (indeed no adaptive proposals at all).
        for key in state:
            if key == "beta":
                continue
            if key.endswith("_deviation"):
                # Pooling deviations are independent Gaussian-prior blocks by
                # population. Local moves avoid one global angle controlling all
                # within-population variances at once.
                assay = next(
                    a
                    for a, prefix in self.adapter.assay_keys.items()
                    if key == prefix + "_deviation"
                )
                pooling = self.data.assays[assay]["pooling"]
                current_out, _ = self.decode(state)
                W = np.column_stack([Z, Y])
                for tip in rng.permutation(self.n):
                    previous = state[key][tip].copy()
                    covariance = current_out["within_cov"][assay][tip]
                    groups = [
                        g
                        for g in self.data.groups
                        if g["assay"] == assay and g["tip"] == tip
                    ]

                    def local_likelihood(value):
                        scale = np.exp(pooling * (value - previous))
                        R = covariance * scale[:, None] * scale[None, :]
                        result = 0.0
                        for group in groups:
                            local = group["local"]
                            V = R[np.ix_(local, local)]
                            L = np.linalg.cholesky(V)
                            residual = group["value"] - W[tip, group["traits"]]
                            quad = residual @ cho_solve((L, True), residual)
                            scatter = np.trace(cho_solve((L, True), group["scatter"]))
                            result -= 0.5 * (
                                group["count"] * (2 * np.log(L.diagonal()).sum() + quad)
                                + scatter
                            )
                        return result

                    state[key][tip] = elliptical_slice(
                        state[key][tip],
                        np.zeros_like(previous),
                        np.eye(len(previous)),
                        local_likelihood,
                        rng,
                    )

                def likelihood(v):
                    trial = {**state, key: v}
                    c = self.cache(trial)
                    return self.log_density(Z, Y, c, tau, widths) + 0.5 * np.sum(v * v)

                state[key] = elliptical_slice(
                    state[key],
                    np.zeros_like(state[key]),
                    np.eye(state[key].size),
                    likelihood,
                    rng,
                )
            else:
                for index in np.ndindex(state[key].shape):

                    def target(v):
                        trial = {k: a.copy() for k, a in state.items()}
                        trial[key][index] = v
                        try:
                            with np.errstate(
                                over="ignore", invalid="ignore", divide="ignore"
                            ):
                                value = self.log_density(
                                    Z, Y, self.cache(trial), tau, widths
                                )
                            return value if np.isfinite(value) else -np.inf
                        except (ValueError, RuntimeError, np.linalg.LinAlgError):
                            return -np.inf

                    state[key][index] = scalar_slice(state[key][index], target, rng)
        return dict(state=state, Z=Z, Y=Y, tau=tau, widths=widths)
