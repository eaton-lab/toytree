"""Independent scaled scalar integration for star-tree threshold posteriors.

The reference function uses no production model, simulator, pruning messages,
or Normal-interval helper. Scaling at the mode allows tiny evidence on large
stars without treating an absolute quadrature tolerance as relative accuracy.
"""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import minimize_scalar
from scipy.special import log_ndtr


def star_reference(times, states, cuts, *, mean=0.0, sd=2.0, root_state=-1):
    """Integrate root moments/categories and log evidence for a known-cut star.

    Missing states are -1. Zero durations constrain the root category exactly;
    sd=0 fixes its liability at mean. Root standardization and mode scaling
    precede integration. The reference checks moderate generating cutpoints;
    a mode beyond 40 prior SDs is rejected rather than silently truncated.
    """
    bounds = np.r_[-np.inf, cuts, np.inf]
    k = len(bounds) - 1
    lo, hi = (
        bounds[root_state : root_state + 2] if root_state >= 0 else (-np.inf, np.inf)
    )
    positive = []
    for t, state in zip(times, states):
        if state < 0:
            continue
        a, b = bounds[state : state + 2]
        if t == 0:
            lo, hi = max(lo, a), min(hi, b)
        else:
            positive.append((a, b, np.sqrt(t)))
    if lo >= hi:
        raise ValueError("Impossible reference observations.")

    repeated = Counter(positive)

    def log_observation(x):
        total = 0.0
        for (a, b, sigma), count in repeated.items():
            a, b = (a - x) / sigma, (b - x) / sigma
            if a > 0:
                a, b = -b, -a
            upper, lower = log_ndtr(b), log_ndtr(a)
            total += count * (upper + np.log(-np.expm1(lower - upper)))
        return total

    if sd == 0:
        if not lo <= mean < hi:
            raise ValueError("Fixed root conflicts with reference observations.")
        probabilities = np.eye(k)[np.searchsorted(cuts, mean, side="right")]
        return dict(
            log_likelihood=float(log_observation(mean)),
            mean=mean,
            sd=0.0,
            probabilities=probabilities.tolist(),
            relative_quadrature_error=0.0,
        )
    lower, upper = (lo - mean) / sd, (hi - mean) / sd

    def log_density(z):
        return -0.5 * z * z - 0.5 * np.log(2 * np.pi) + log_observation(mean + sd * z)

    search_lo, search_hi = max(lower, -40), min(upper, 40)
    if search_lo >= search_hi:
        raise ValueError("Reference mode search misses observation support.")
    optimum = minimize_scalar(
        lambda z: -log_density(z),
        method="bounded",
        bounds=(search_lo, search_hi),
        options={"xatol": 1e-11},
    )
    if not optimum.success or abs(optimum.x) > 39.9:
        raise ValueError("Reference mode search requires a wider independent audit.")
    mode, peak = optimum.x, -optimum.fun
    split = sorted(
        {lower, upper, mode, *[float((c - mean) / sd) for c in cuts if lo < c < hi]}
    )
    total = np.zeros(3 + k)
    errors = 0.0
    for a, b in zip(split[:-1], split[1:]):
        if a == b:
            continue

        def integrand(z):
            mass = np.exp(log_density(z) - peak)
            state = np.searchsorted(cuts, mean + sd * z, side="right")
            value = np.zeros(3 + k)
            value[:3] = [1.0, z - mode, (z - mode) ** 2]
            value[3 + state] = 1.0
            return mass * value

        value, error = quad_vec(integrand, a, b, epsabs=1e-11, epsrel=1e-11)
        total += value
        errors += error
    mass = total[0]
    center = total[1] / mass
    variance = total[2] / mass - center**2
    return dict(
        log_likelihood=float(peak + np.log(mass)),
        mean=float(mean + sd * (mode + center)),
        sd=float(sd * np.sqrt(variance)),
        probabilities=(total[3:] / mass).tolist(),
        relative_quadrature_error=float(errors / mass),
    )


def audit(manifest, output):
    """Compare saved adaptive results with independently integrated star targets."""
    import toytree
    from validation.pcm_inference.run_validation import write_json

    saved = json.loads(Path(manifest).read_text())
    rows = []
    for task in saved["tasks"]:
        case = task["case"]
        tree = toytree.tree(case["newick"])
        if tree.nnodes != tree.ntips + 1:
            continue
        record = json.loads(Path(task["path"]).read_text())
        if record["identity"] != task["identity"]:
            raise ValueError("Audit cache identity mismatch.")
        states = [-1 if s is None else int(s) for s in case["observed"]]
        fixed = case.get("root_fixed")
        reference = star_reference(
            [n.dist for n in tree[: tree.ntips]],
            states[: tree.ntips],
            case["truth_cuts"],
            mean=case["priors"]["root_mean"] if fixed is None else fixed,
            sd=case["priors"]["root_sd"] if fixed is None else 0.0,
            root_state=states[-1],
        )
        row = dict(
            id=case["id"],
            ntips=tree.ntips,
            reference=reference,
            adaptive_status=record["status"],
            passed=False,
        )
        fit = record.get("result")
        if fit is not None:
            index = fit["nodes"].index(tree.nnodes - 1)
            logerr = abs(fit["log_likelihood"] - reference["log_likelihood"])
            momenterr = float(
                np.max(
                    np.abs(
                        np.asarray(fit["moments"][index])
                        - [reference["mean"], reference["sd"]]
                    )
                )
            )
            momenterr /= case["priors"]["root_sd"] if fixed is None else 1.0
            proberr = float(
                np.max(
                    np.abs(
                        np.asarray(fit["probabilities"][index])
                        - reference["probabilities"]
                    )
                )
            )
            row.update(
                loglik_error=logerr,
                scaled_moment_error=momenterr,
                probability_error=proberr,
                passed=record["stable"]
                and logerr <= 1e-6
                and momenterr <= 1e-5
                and proberr <= 1e-6
                and reference["relative_quadrature_error"] < 1e-8,
            )
        rows.append(row)
    result = dict(
        reference="Independent mode-scaled adaptive scalar integration.",
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        cases=rows,
        summary=dict(cases=len(rows), passed=sum(r["passed"] for r in rows)),
    )
    write_json(Path(output), result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output", required=True)
    arguments = parser.parse_args()
    print(json.dumps(audit(arguments.manifest, arguments.output)["summary"], indent=2))
