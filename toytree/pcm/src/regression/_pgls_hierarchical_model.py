"""Analytically marginalized affine Gaussian population/assay model.

For row-major population states W=[Z,Y], covariance is
C_z kron G.T Sigma_z G + C_y kron diag(0,Sigma_y), G=[I,B].
The likelihood selects observed entries, adds independent assay error blocks,
and retains the within-replicate scatter likelihood after compression.
"""

import numpy as np
from scipy.linalg import block_diag, cho_solve

from toytree.pcm.src._shared._bayesian_nuts import NUTSTarget, optional_pyro


class HierarchicalAdapter:
    """Own density and transforms; keep optional tensor imports lazy."""

    def __init__(self, data, priors, fixed, lambda_, bounds, predictor_lambda):
        _, torch = optional_pyro()
        self.torch = torch
        self.data, self.priors, self.fixed = data, priors, fixed
        self.lambda_, self.bounds, self.predictor_lambda = (
            lambda_,
            bounds,
            predictor_lambda,
        )
        self.tensor = lambda x: torch.as_tensor(x, dtype=torch.float64)
        self.p, self.q = len(data.predictors), len(data.responses)
        self.n, self.d = len(data.tips), len(data.traits)
        self.f = data.design.shape[1]
        self.K = self.tensor(data.kernel)
        self.Cz = predictor_lambda * self.K + (1 - predictor_lambda) * torch.diag(
            self.K.diag()
        )
        self.X, self.y = self.tensor(data.design), self.tensor(data.values)
        self.tips = torch.tensor(data.obs_tip, dtype=torch.long)
        self.traits = torch.tensor(data.obs_trait, dtype=torch.long)
        self.oz = self.Cz[self.tips[:, None], self.tips]
        self.ok = self.K[self.tips[:, None], self.tips]
        self.od = torch.diag(self.K.diag())[self.tips[:, None], self.tips]
        self.corr_transform = torch.distributions.transforms.CorrCholeskyTransform()
        self.shapes = {}
        if "beta" not in fixed:
            self.shapes["beta"] = (self.f + self.p, self.q)
        if "predictor_mean" not in fixed:
            self.shapes["predictor_mean"] = (self.p,)
        for key, dim in [("predictor", self.p), ("residual", self.q)]:
            if key + "_cov" not in fixed:
                self.shapes[key + "_log_sd"] = (dim,)
                if dim > 1:
                    self.shapes[key + "_corr"] = (dim * (dim - 1) // 2,)
        if lambda_ is None:
            self.shapes["lambda_logit"] = ()
        self.assay_keys = {}
        self.assay_cache = {}
        offset, gids = 0, []
        for gi, group in enumerate(data.groups):
            gids.extend([gi] * len(group["traits"]))
            group["slice"] = slice(offset, offset + len(group["traits"]))
            offset += len(group["traits"])
        gids = np.array(gids)
        self.known_noise = None
        if data.mode == "summary":
            self.known_noise = self.tensor(
                block_diag(*[g["known_error"] for g in data.groups])
            )
        else:
            for ai, (assay, spec) in enumerate(data.assays.items()):
                key = f"assay_{ai}"
                self.assay_keys[assay] = key
                dim = len(spec["traits"])
                self.shapes[key + "_log_sd"] = (dim,)
                if spec["pooling"] > 0:
                    self.shapes[key + "_deviation"] = (self.n, dim)
                if dim > 1 and spec["covariance"] == "correlated":
                    self.shapes[key + "_corr"] = (dim * (dim - 1) // 2,)
                local = np.array(
                    [
                        list(spec["indices"]).index(t) if t in spec["indices"] else 0
                        for t in data.obs_trait
                    ]
                )
                belongs = np.isin(data.obs_trait, spec["indices"])
                inverse_counts = np.concatenate(
                    [np.repeat(1 / g["count"], len(g["traits"])) for g in data.groups]
                )
                mask = (gids[:, None] == gids) & belongs[:, None] & belongs
                batches = []
                patterns = sorted(
                    set(tuple(g["local"]) for g in data.groups if g["assay"] == assay)
                )
                for pattern in patterns:
                    gs = [
                        g
                        for g in data.groups
                        if g["assay"] == assay and tuple(g["local"]) == pattern
                    ]
                    batches.append(
                        (
                            torch.tensor([g["tip"] for g in gs]),
                            torch.tensor(pattern),
                            self.tensor([g["count"] for g in gs]),
                            self.tensor(np.array([g["scatter"] for g in gs])),
                        )
                    )
                self.assay_cache[assay] = (
                    torch.tensor(local),
                    self.tensor(mask * inverse_counts[:, None]),
                    batches,
                )
        self.target = NUTSTarget(
            self.potential,
            self.initialize,
            self.shapes,
            metadata={
                "model": "hierarchical PGLS",
                "likelihood": "marginal Gaussian with replicate scatter",
                "data_fingerprint": data.fingerprint,
            },
        )

    def covariance(self, z, key, dim, prior_scale, correlated=True):
        """HalfNormal SDs and LKJ on correlation, with both Jacobians."""
        t = self.torch
        log_sd = z[key + "_log_sd"]
        sd = log_sd.exp()
        lp = (
            t.distributions.HalfNormal(self.tensor(prior_scale)).log_prob(sd).sum()
            + log_sd.sum()
        )
        corr = t.eye(dim, dtype=t.float64)
        if dim > 1 and correlated:
            raw = z[key + "_corr"]
            L = self.corr_transform(raw)
            lp = lp + t.distributions.LKJCholesky(
                dim, self.tensor(self.priors["lkj_eta"])
            ).log_prob(L)
            lp = lp + self.corr_transform.log_abs_det_jacobian(raw, L)
            corr = L @ L.T
        return sd[:, None] * corr * sd, lp, sd, corr

    def decode(self, z):
        """Transform to model parameters and sum proper parameter priors."""
        t = self.torch
        lp = self.tensor(0.0)
        out = {}
        for key, scale in [("beta", "beta_scale"), ("predictor_mean", "mean_scale")]:
            out[key] = self.tensor(self.fixed[key]) if key in self.fixed else z[key]
            if key not in self.fixed:
                lp = (
                    lp
                    + t.distributions.Normal(
                        self.tensor(0.0), self.tensor(self.priors[scale])
                    )
                    .log_prob(out[key])
                    .sum()
                )
        for key, dim in [("predictor", self.p), ("residual", self.q)]:
            if key + "_cov" in self.fixed:
                out[key + "_cov"] = self.tensor(self.fixed[key + "_cov"])
            else:
                out[key + "_cov"], add, _, _ = self.covariance(
                    z, key, dim, self.priors[key + "_scale"]
                )
                lp = lp + add
        if self.lambda_ is None:
            raw = z["lambda_logit"]
            lo, hi = self.bounds
            out["lambda"] = lo + (hi - lo) * raw.sigmoid()
            # Uniform in the bounded lambda interval; logit Jacobian cancels its width.
            lp = lp + t.nn.functional.logsigmoid(raw) + t.nn.functional.logsigmoid(-raw)
        else:
            out["lambda"] = self.tensor(self.lambda_)
        out["within_cov"] = {}
        for assay, key in self.assay_keys.items():
            spec = self.data.assays[assay]
            dim = len(spec["traits"])
            _, add, sd, corr = self.covariance(
                z,
                key,
                dim,
                self.priors["within_scale"],
                spec["covariance"] == "correlated",
            )
            lp = lp + add
            if spec["pooling"] > 0:
                deviation = z[key + "_deviation"]
                lp = (
                    lp
                    + t.distributions.Normal(self.tensor(0.0), self.tensor(1.0))
                    .log_prob(deviation)
                    .sum()
                )
                sd = sd * (spec["pooling"] * deviation).exp()
            else:
                sd = sd.expand(self.n, dim)
            out["within_cov"][assay] = sd[:, :, None] * corr * sd[:, None, :]
        return out, lp

    def components(self, out):
        """Mean and between-population trait covariance factors."""
        t = self.torch
        beta, mu = out["beta"], out["predictor_mean"]
        G = t.cat([t.eye(self.p, dtype=t.float64), beta[self.f :]], dim=1)
        S = G.T @ out["predictor_cov"] @ G
        U = t.nn.functional.pad(out["residual_cov"], (self.p, 0, self.p, 0))
        mean = t.cat(
            [mu.expand(self.n, self.p), self.X @ beta[: self.f] + mu @ beta[self.f :]],
            dim=1,
        )
        return mean, S, U

    def observation_noise(self, out):
        """Block-diagonal mean noise and exact residual sufficient-statistic density."""
        t = self.torch
        if self.known_noise is not None:
            return self.known_noise, self.tensor(0.0)
        noise = t.zeros((len(self.y), len(self.y)), dtype=t.float64)
        correction = self.tensor(0.0)
        for assay, (local, mask, batches) in self.assay_cache.items():
            cov = out["within_cov"][assay]
            noise = noise + cov[self.tips[:, None], local[:, None], local] * mask
            for tip, keep, count, scatter in batches:
                R = cov[tip][:, keep[:, None], keep]
                L = t.linalg.cholesky(R)
                logdet = 2 * L.diagonal(dim1=-2, dim2=-1).log().sum(-1)
                quad = t.cholesky_solve(scatter, L).diagonal(dim1=-2, dim2=-1).sum(-1)
                correction = (
                    correction
                    - 0.5
                    * (
                        (count - 1) * (len(keep) * np.log(2 * np.pi) + logdet)
                        + quad
                        + len(keep) * count.log()
                    ).sum()
                )
        return noise, correction

    def log_likelihood(self, out):
        t = self.torch
        mean, S, U = self.components(out)
        noise, correction = self.observation_noise(out)
        C = (
            self.oz * S[self.traits[:, None], self.traits]
            + (out["lambda"] * self.ok + (1 - out["lambda"]) * self.od)
            * U[self.traits[:, None], self.traits]
            + noise
        )
        L = t.linalg.cholesky(C)
        residual = self.y - mean[self.tips, self.traits]
        white = t.linalg.solve_triangular(L, residual[:, None], upper=False)
        return (
            -0.5
            * (
                len(self.y) * np.log(2 * np.pi)
                + 2 * L.diag().log().sum()
                + white.square().sum()
            )
            + correction
        )

    def potential(self, z):
        out, lp = self.decode(z)
        return -(self.log_likelihood(out) + lp)

    def initialize(self, rng):
        """Finite small random perturbations of prior-scale centers."""
        result = {}
        for name, shape in self.shapes.items():
            result[name] = rng.normal(0, 0.05, shape)
            if name.endswith("_log_sd"):
                scale = (
                    self.priors["within_scale"]
                    if name.startswith("assay_")
                    else self.priors[name.split("_")[0] + "_scale"]
                )
                result[name] += np.log(scale)
        return result

    def numpy_parameters(self, z):
        with self.torch.no_grad():
            out, _ = self.decode({k: self.tensor(v) for k, v in z.items()})
        return {
            k: (
                {a: v.numpy() for a, v in value.items()}
                if isinstance(value, dict)
                else value.numpy()
            )
            for k, value in out.items()
        }


def population_condition(data, out, predictor_lambda, rng=None):
    """Gaussian conditioning or Matheron draws, including fully withheld tips.

    Conditional simulation avoids factoring a covariance difference and needs
    no jitter or clipping when exact/near-exact observations constrain states.
    """
    p, q = len(data.predictors), len(data.responses)
    n, f, d = len(data.tips), data.design.shape[1], len(data.traits)
    G = np.concatenate([np.eye(p), out["beta"][f:]], axis=1)
    S = G.T @ out["predictor_cov"] @ G
    U = np.pad(out["residual_cov"], ((p, 0), (p, 0)))
    Kz = predictor_lambda * data.kernel + (1 - predictor_lambda) * np.diag(
        data.kernel.diagonal()
    )
    Ky = out["lambda"] * data.kernel + (1 - out["lambda"]) * np.diag(
        data.kernel.diagonal()
    )
    mean = np.column_stack(
        [
            np.tile(out["predictor_mean"], (n, 1)),
            data.design @ out["beta"][:f] + out["predictor_mean"] @ out["beta"][f:],
        ]
    )
    full = np.kron(Kz, S) + np.kron(Ky, U)
    selected = data.obs_tip * d + data.obs_trait
    blocks = [
        g["known_error"]
        if g["known_error"] is not None
        else out["within_cov"][g["assay"]][g["tip"]][np.ix_(g["local"], g["local"])]
        / g["count"]
        for g in data.groups
    ]
    noise = block_diag(*blocks)
    observed = full[np.ix_(selected, selected)] + noise
    L = np.linalg.cholesky(observed)
    gain = full[:, selected]
    if rng is None:
        cm = mean.ravel() + gain @ cho_solve(
            (L, True), data.values - mean.ravel()[selected]
        )
        cc = full - gain @ cho_solve((L, True), gain.T)
        return cm.reshape(n, d), (cc + cc.T) / 2
    z = (
        np.linalg.cholesky(Kz)
        @ rng.normal(size=(n, p))
        @ np.linalg.cholesky(out["predictor_cov"]).T
    )
    y = (
        z @ out["beta"][f:]
        + np.linalg.cholesky(Ky)
        @ rng.normal(size=(n, q))
        @ np.linalg.cholesky(out["residual_cov"]).T
    )
    prior = mean + np.column_stack([z, y])
    eps = np.concatenate(
        [np.linalg.cholesky(block) @ rng.normal(size=len(block)) for block in blocks]
    )
    residual = data.values - prior.ravel()[selected] - eps
    return (prior.ravel() + gain @ cho_solve((L, True), residual)).reshape(n, d)
