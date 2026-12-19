"""Independent star-tree posterior integrals for root category probabilities.

Gaussian transition densities and Normal priors are specified directly here;
no production simulator, transition helper, conditional, or sampler is used.
"""

from functools import lru_cache

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import ndtr
from scipy.stats import norm

CASES = {
    "tied": dict(
        model="OU", alpha=0.8, optima=[0.2], root="optimum", free={"theta0": (0.2, 1.0)}
    ),
    "joint": dict(
        model="OU",
        alpha=0.8,
        optima=[0.2],
        root="optimum",
        free={"log_alpha": (-0.3, 0.6), "theta0": (0.2, 1.0)},
    ),
    "regime": dict(
        model="OU",
        alpha=0.8,
        optima=[0.2, -0.1],
        root="optimum",
        codes=[0, 1, 1],
        free={"theta1": (-0.1, 0.8), "theta0": (0.2, 0.8)},
    ),
    "tied_gap": dict(
        model="OU",
        alpha=0.8,
        optima=[0.2],
        root="optimum",
        free={"gap0": (-0.2, 0.5), "theta0": (0.2, 1.0)},
    ),
    "fixed_gap_bm": dict(model="BM", root=0.8, free={"gap0": (-0.2, 0.5)}),
    "fixed_gap_ou": dict(
        model="OU", alpha=0.8, optima=[0.3], root=0.8, free={"gap0": (-0.2, 0.5)}
    ),
    "fixed_multigap": dict(
        model="OU",
        alpha=0.8,
        optima=[0.3],
        root=0.8,
        states=[0, 1, 3],
        cuts=[0, 0.8, 1.6],
        free={"gap0": (-0.2, 0.5), "gap1": (-0.3, 0.5)},
    ),
}


def unpack(case, values):
    """Translate independent coordinates into physical parameters."""
    optima = np.array(
        [values.get(f"theta{i}", v) for i, v in enumerate(case.get("optima", [0]))]
    )
    root = optima[0] if case["root"] == "optimum" else case["root"]
    alpha = (
        np.exp(values["log_alpha"]) if "log_alpha" in values else case.get("alpha", 0)
    )
    cuts = np.asarray(case.get("cuts", [0, 0.8]), float)
    if "gap0" in case["free"]:
        cuts = np.r_[
            0, np.cumsum([np.exp(values[f"gap{i}"]) for i in range(len(cuts) - 1)])
        ]
    return root, alpha, optima, cuts


def likelihood(case, values):
    """Compute the observed-tip likelihood from three independent edge laws."""
    root, alpha, optima, cuts = unpack(case, values)
    times = np.array([0.3, 0.6, 1.0])
    codes = case.get("codes", [0, 0, 0])
    if case["model"] == "BM":
        means, variance = root, times
    else:
        a = np.exp(-alpha * times)
        means = a * root + (1 - a) * optima[codes]
        variance = -np.expm1(-2 * alpha * times) / (2 * alpha)
    states = np.array(case.get("states", [0, 1, 2]))
    bounds = np.r_[-np.inf, cuts, np.inf]
    mass = ndtr((bounds[states + 1] - means) / np.sqrt(variance)) - ndtr(
        (bounds[states] - means) / np.sqrt(variance)
    )
    return np.prod(mass), int(np.sum(root >= cuts))


@lru_cache(None)
def integrate(name, tolerance=2e-9):
    """Integrate posterior root probabilities, splitting category boundaries."""
    case = CASES[name]
    names = list(case["free"])
    nstates = len(case.get("cuts", [0, 0.8])) + 1
    errors = []

    def nested(level, values):
        if level == len(names):
            value, state = likelihood(case, values)
            return value * np.r_[1.0, np.arange(nstates) == state]
        key = names[level]
        mean, sd = case["free"][key]
        lower, upper = mean - 9 * sd, mean + 9 * sd
        points = []
        if key == "theta0" and case["root"] == "optimum":
            points = unpack(case, {**values, key: mean})[3]
        elif key.startswith("gap") and case["root"] != "optimum":
            # The current gap can cross the fixed root after preceding gaps.
            root = case["root"]
            offsets = [0.0] + list(
                np.cumsum([np.exp(v) for k, v in values.items() if k.startswith("gap")])
            )
            points = [np.log(root - b) for b in offsets if root > b]
        answer, error = quad_vec(
            lambda x: norm.pdf(x, mean, sd) * nested(level + 1, {**values, key: x}),
            lower,
            upper,
            points=[p for p in points if lower < p < upper],
            epsabs=tolerance * 0.01,
            epsrel=tolerance,
            limit=200,
        )
        errors.append(error)
        return answer

    result = nested(0, {})
    return dict(
        evidence=float(result[0]),
        probabilities=(result[1:] / result[0]).tolist(),
        estimated_error=len(names) * max(errors) / result[0],
        prior_tail_bound=4 * len(names) * norm.sf(9) / result[0],
    )
