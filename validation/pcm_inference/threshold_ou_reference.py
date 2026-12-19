"""Independent small-star posterior integrals for OU threshold validation.

Only NumPy/SciPy probability laws are used. No production OU transitions,
liability conditionals, category mapper or sampler is called by these targets.
"""

from functools import lru_cache

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import ndtr
from scipy.stats import norm

REFERENCE_CASES = {
    "optimum": dict(
        times=[0.3, 0.6, 1.0],
        states=[0, 1, 2],
        cuts=[0.0, 0.8],
        alpha=0.8,
        optima=[0.2],
        root_model="optimum",
        free={"optimum[0]": (0.2, 1.0)},
    ),
    "alpha": dict(
        times=[0.3, 0.6, 1.0],
        states=[0, 1, 2],
        cuts=[0.0, 0.8],
        alpha=0.8,
        optima=[0.3],
        root_model="optimum",
        free={"log_alpha": (-0.3, 0.7)},
    ),
    "joint": dict(
        times=[0.3, 0.6, 1.0],
        states=[0, 1, 2],
        cuts=[0.0, 0.8],
        alpha=0.8,
        optima=[0.2],
        root_model="optimum",
        free={"log_alpha": (-0.3, 0.6), "optimum[0]": (0.2, 1.0)},
    ),
    "root_gap": dict(
        times=[0.3, 0.6, 1.0],
        states=[0, 1, 2],
        cuts=[0.0, 0.8],
        alpha=0.8,
        optima=[0.3],
        root_model="prior",
        root=0.1,
        free={"log_gap[0]": (-0.2, 0.5), "root": (0.1, 1.0)},
    ),
    "root_observation": dict(
        times=[0.3, 0.6, 1.0],
        states=[0, 1, 2],
        cuts=[0.0, 0.8],
        alpha=0.8,
        optima=[0.2],
        root_model="optimum",
        root_state=1,
        free={"optimum[0]": (0.2, 1.0)},
    ),
    "regime": dict(
        times=[0.3, 0.5, 0.8, 1.1],
        states=[0, 1, 2, 1],
        cuts=[0.0, 0.8],
        alpha=0.8,
        optima=[0.2, -0.1],
        codes=[0, 1, 1, 0],
        root_model="optimum",
        free={"optimum[1]": (-0.1, 0.8), "optimum[0]": (0.2, 0.8)},
    ),
    "alpha_prior_root": dict(
        times=[0.3, 0.6, 1.0],
        states=[0, 1, 2],
        cuts=[0.0, 0.8],
        alpha=0.8,
        optima=[0.3],
        root_model="prior",
        root=0.1,
        free={"log_alpha": (-0.3, 0.6), "root": (0.1, 0.8)},
    ),
    "alpha_fixed_root_regime": dict(
        times=[0.3, 0.5, 0.8, 1.1],
        states=[0, 1, 2, 1],
        cuts=[0.0, 0.8],
        alpha=0.8,
        optima=[0.2, -0.1],
        codes=[0, 1, 1, 0],
        root_model="fixed",
        root=0.1,
        free={"log_alpha": (-0.3, 0.6)},
    ),
}


def unpack(case, values):
    """Resolve independent reference coordinates into process and cut parameters."""
    alpha = np.exp(values["log_alpha"]) if "log_alpha" in values else case["alpha"]
    optima = np.array(
        [values.get(f"optimum[{i}]", x) for i, x in enumerate(case["optima"])]
    )
    root = (
        optima[0]
        if case["root_model"] == "optimum"
        else values.get("root", case.get("root", 0.0))
    )
    cuts = (
        np.array([0.0, np.exp(values["log_gap[0]"])])
        if "log_gap[0]" in values
        else np.array(case["cuts"])
    )
    return alpha, optima, root, cuts


def star_likelihood(case, values):
    """Multiply terminal interval masses given root and process values."""
    alpha, optima, root, cuts = unpack(case, values)
    times = np.array(case["times"])
    states = np.array(case["states"])
    attenuation = np.exp(-alpha * times)
    means = (
        attenuation * root
        + (1 - attenuation) * optima[np.array(case.get("codes", [0] * len(times)))]
    )
    sd = np.sqrt((1 - np.exp(-2 * alpha * times)) / (2 * alpha))
    limits = np.r_[-np.inf, cuts, np.inf]
    probabilities = ndtr((limits[states + 1] - means) / sd) - ndtr(
        (limits[states] - means) / sd
    )
    root_category = int(np.sum(root >= cuts))
    if case.get("root_state", root_category) != root_category:
        return 0.0
    return float(np.prod(probabilities))


def moment_tail_error_bound(case, evidence, moments):
    """Bound omitted posterior moments using prior fourth moments and Cauchy–Schwarz.

    Every likelihood factor is a probability, hence at most one. The reference
    vector contains powers through two and one root/optimum product. A maximum
    prior fourth moment bounds all of their squared magnitudes; probability
    components are bounded by one. The second term bounds normalization error.
    """
    fourth = [1.0, case["alpha"] ** 4, np.log(case["alpha"]) ** 4]
    fourth.extend(np.asarray(case["optima"]) ** 4)
    fourth.append(case.get("root", 0.0) ** 4)
    for key, (mean, sd) in case["free"].items():
        fourth.append(mean**4 + 6 * mean**2 * sd**2 + 3 * sd**4)
        if key.startswith("log_"):
            fourth.append(np.exp(4 * mean + 8 * sd**2))
    probability = 2 * len(case["free"]) * norm.sf(9)
    return float(
        (
            np.sqrt(max(fourth) * probability)
            + max(map(abs, moments.values())) * probability
        )
        / evidence
    )


@lru_cache(maxsize=None)
def integrate_case(name, tolerance=2e-9):
    """Integrate first/second/cross moments and root probabilities together."""
    case = REFERENCE_CASES[name]
    names = list(case["free"])
    quantities = ["root", "alpha", "log_alpha"] + [
        f"optimum[{i}]" for i in range(len(case["optima"]))
    ]
    if "log_gap[0]" in names:
        quantities += ["log_gap[0]", "threshold[1]"]
    labels = ["evidence"] + quantities + [f"{x}**2" for x in quantities]
    labels += ["root*optimum[-1]"] + [
        f"root_probability[{i}]" for i in range(len(case["cuts"]) + 1)
    ]
    errors = []

    def integrand(values):
        alpha, optima, root, cuts = unpack(case, values)
        numbers = [root, alpha, np.log(alpha), *optima]
        if "log_gap[0]" in names:
            numbers += [values["log_gap[0]"], cuts[1]]
        category = int(np.sum(root >= cuts))
        moments = np.r_[
            1.0,
            numbers,
            np.square(numbers),
            root * optima[-1],
            np.arange(len(cuts) + 1) == category,
        ]
        return star_likelihood(case, values) * moments

    def integrate(level, values):
        if level == len(names):
            return integrand(values)
        key = names[level]
        mean, sd = case["free"][key]
        lower, upper = mean - 9 * sd, mean + 9 * sd
        points = []
        # Split indicator discontinuities exactly when the root is the innermost
        # integral; free gaps are outside it in the declared parameter order.
        if key == "root" or (key == "optimum[0]" and case["root_model"] == "optimum"):
            cuts = unpack(case, values)[3]
            points = [float(x) for x in cuts if lower < x < upper]

        def function(x):
            nested = dict(values)
            nested[key] = x
            return norm.pdf(x, mean, sd) * integrate(level + 1, nested)

        answer, error = quad_vec(
            function,
            lower,
            upper,
            epsabs=tolerance * 0.02,
            epsrel=tolerance,
            points=points,
            limit=180,
        )
        errors.append(float(error))
        return answer

    result = integrate(0, {})
    evidence = result[0]
    if not np.isfinite(result).all() or evidence <= 0:
        raise RuntimeError("Reference integral failed.")
    moments = dict(zip(labels[1:], map(float, result[1:] / evidence)))
    return dict(
        case=name,
        evidence=float(evidence),
        moments=moments,
        prior_moment_tail_error_bound=moment_tail_error_bound(case, evidence, moments),
        estimated_integrated_error_bound=len(names) * max(errors) / evidence,
        maximum_quadrature_error=max(errors) / evidence,
        tolerance=tolerance,
        normal_prior_tail_probability_bound=float(2 * len(names) * norm.sf(9)),
    )


@lru_cache(maxsize=None)
def missing_tip_target(name, duration=0.45, tolerance=2e-9):
    """Integrate a new terminal category over the independently defined posterior."""
    case = REFERENCE_CASES[name]
    keys = list(case["free"])
    regime = len(case["optima"]) - 1
    errors = []

    def integrate(level, values):
        if level == len(keys):
            alpha, optima, root, cuts = unpack(case, values)
            decay = np.exp(-alpha * duration)
            mean = decay * root + (1 - decay) * optima[regime]
            sd = np.sqrt((1 - np.exp(-2 * alpha * duration)) / (2 * alpha))
            probabilities = np.diff(ndtr((np.r_[-np.inf, cuts, np.inf] - mean) / sd))
            return star_likelihood(case, values) * np.r_[1.0, probabilities]
        key = keys[level]
        mean, sd = case["free"][key]

        def function(x):
            return norm.pdf(x, mean, sd) * integrate(level + 1, {**values, key: x})

        value, error = quad_vec(
            function,
            mean - 9 * sd,
            mean + 9 * sd,
            epsabs=tolerance * 0.02,
            epsrel=tolerance,
        )
        errors.append(error)
        return value

    value = integrate(0, {})
    return dict(
        probabilities=(value[1:] / value[0]).tolist(),
        maximum_quadrature_error=float(max(errors) / value[0]),
        normal_prior_tail_probability_bound=float(2 * len(keys) * norm.sf(9)),
        tolerance=tolerance,
    )
