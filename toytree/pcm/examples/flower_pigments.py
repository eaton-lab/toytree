"""Synthetic whole-bud flower measurements for comparative genomics examples.

This is a teaching generator, not an independent statistical validation oracle.
It uses the public Gaussian regression simulator and keeps generating population
states separate from independently sampled RNA, chemistry, and image specimens.
"""

from dataclasses import dataclass

import numpy as np
import pandas as pd

import toytree
from toytree.pcm.src._shared.validation import get_rng, validate_positive_int
from toytree.utils import ToytreeError


@dataclass
class FlowerPigmentExample:
    """Separate analysis observations, generating truth, and model metadata."""

    tree: object
    population: pd.DataFrame
    rna: pd.DataFrame
    chemistry: pd.DataFrame
    images: pd.DataFrame
    annotation: pd.DataFrame
    truth: dict


def simulate_flower_pigments(
    mechanism="reciprocal",
    *,
    ntips=40,
    nrep=3,
    seed=81031,
    cutoffs=None,
    widths=None,
    expression_noise=0.2,
):
    """Generate a fixed-design example with repeated expression shifts.

    ``mechanism`` is reciprocal, shared, threshold, sigmoid, or null. Nonlinear
    mechanisms accept a scalar or length-two cutoff vector. Sigmoid widths
    (one per pathway) span the 10--90% transition in TF expression units. The shifted TF
    predictor is exogenous; Gaussian regression disturbances have lambda 0.7.
    Plant IDs belong to separate assays and are not cross-assay matches. RNA
    flower and leaf specimens also have distinct identities in this example.
    Color-like coordinates are a synthetic linear map, not a spectral model.
    """
    if mechanism not in {"reciprocal", "shared", "threshold", "sigmoid", "null"}:
        raise ToytreeError("Unknown example mechanism.")
    if not np.isfinite(expression_noise) or expression_noise <= 0:
        raise ToytreeError("expression_noise must be positive.")
    tau = np.broadcast_to(
        np.asarray(0.2 if cutoffs is None else cutoffs, float), (2,)
    ).copy()
    width = np.broadcast_to(
        np.asarray(1.0 if widths is None else widths, float), (2,)
    ).copy()
    if not np.isfinite(tau).all() or not np.isfinite(width).all() or (width <= 0).any():
        raise ToytreeError("Cutoffs must be finite and widths positive.")
    ntips = validate_positive_int(ntips, "ntips")
    nrep = validate_positive_int(nrep, "nrep")
    if ntips < 16:
        raise ToytreeError("The repeated-shift example needs at least 16 tips.")
    rng = get_rng(seed)
    tree = toytree.rtree.unittree(ntips, seed=int(rng.integers(2**31)))
    tips = tree.get_tip_labels()
    tf = tree.pcm.simulate_pgls_multivariate(
        "~1",
        pd.DataFrame([[0.0]], index=["Intercept"], columns=["tf_flower"]),
        np.array([[0.4]]),
        lambda_=0.8,
        seed=rng,
    )
    chosen, used = [], set()
    # Topology-only branch selection; no response or fitted significance is used.
    candidates = [node for node in tree if node.up is not None]
    candidates.sort(key=lambda node: (not 2 <= len(node.get_leaves()) <= 5, node.idx))
    for node in candidates:
        descendants = {leaf.idx for leaf in node.get_leaves()}
        if descendants & used or len(descendants) > 5:
            continue
        shift = 1.8 if len(chosen) % 2 == 0 else -1.8
        tf.iloc[sorted(descendants), 0] += shift
        chosen.append(dict(node=node.idx, descendants=sorted(descendants), shift=shift))
        used.update(descendants)
        if len(chosen) == 6:
            break
    tf.tf_flower = (tf.tf_flower - tf.tf_flower.mean()) / tf.tf_flower.std()
    predictor = tf.copy()
    predictor["driver"] = (
        (tf.tf_flower > 0.2).astype(float) if mechanism == "threshold" else tf.tf_flower
    )
    effects = {
        "reciprocal": [0.9, -0.8],
        "shared": [0.9, 0.8],
        "threshold": [1.8, -1.6],
        "sigmoid": [1.8, -1.6],
        "null": [0.0, 0.0],
    }[mechanism]
    coefficients = pd.DataFrame(
        [[0.2, 0.1], effects],
        index=["Intercept", "driver"],
        columns=["anthocyanin_module", "carotenoid_module"],
    )
    modules = tree.pcm.simulate_pgls_multivariate(
        "~driver",
        coefficients,
        np.array([[0.16, 0.04], [0.04, 0.16]]),
        predictor[["driver"]],
        lambda_=0.7,
        seed=rng,
    )
    if mechanism in {"threshold", "sigmoid"}:
        from scipy.special import expit

        driver = (tf.tf_flower.to_numpy()[:, None] > tau).astype(float)
        if mechanism == "sigmoid":
            driver = expit(
                2 * np.log(9) * (tf.tf_flower.to_numpy()[:, None] - tau) / width
            )
        # Preserve the same Gaussian disturbances while replacing only the mean.
        modules += (driver - predictor.driver.to_numpy()[:, None]) * np.array(effects)
    pigment_coefficients = pd.DataFrame(
        [[1.5, 1.2], [0.8, 0.0], [0.0, 0.9]],
        index=["Intercept", *modules.columns],
        columns=["log_anthocyanin", "log_carotenoid"],
    )
    pigments = tree.pcm.simulate_pgls_multivariate(
        "~anthocyanin_module + carotenoid_module",
        pigment_coefficients,
        np.diag([0.04, 0.04]),
        modules,
        lambda_=0.7,
        seed=rng,
    )
    color_coefficients = pd.DataFrame(
        [[0, 0], [12, -5], [3, 12]],
        index=["Intercept", *pigments.columns],
        columns=["color_a", "color_b"],
    )
    colors = tree.pcm.simulate_pgls_multivariate(
        "~log_anthocyanin + log_carotenoid",
        color_coefficients,
        np.array([[4, 1], [1, 4]]),
        pigments,
        lambda_=0.7,
        seed=rng,
    )
    population = pd.concat([tf, modules, pigments, colors], axis=1)
    population["tf_leaf"] = 0.25 * population.tf_flower + rng.normal(0, 0.5, ntips)
    population["tf_decoy"] = population.tf_flower + rng.normal(0, 0.3, ntips)
    for gene in range(4):
        population[f"tf_null_{gene}"] = rng.normal(size=ntips)
    rna, chemistry, images, annotation = [], [], [], []
    for pathway in ["anthocyanin", "carotenoid"]:
        annotation.extend(
            dict(gene=f"{pathway}_{g}", role="structural", pathway=pathway)
            for g in range(6)
        )
    candidates = ["tf_candidate", "tf_decoy", *[f"tf_null_{g}" for g in range(4)]]
    annotation.extend(dict(gene=gene, role="TF", pathway=None) for gene in candidates)
    for tip in tips:
        row = population.loc[tip]
        for rep in range(nrep):
            for tissue in ["flower", "leaf"]:
                sample = dict(
                    species=tip, plant=f"rna_{tip}_{tissue}_{rep}", tissue=tissue
                )
                sample["tf_candidate"] = (
                    5 + row[f"tf_{tissue}"] + rng.normal(0, expression_noise)
                )
                for gene in candidates[1:]:
                    sample[gene] = 5 + row[gene] + rng.normal(0, 0.2)
                for pathway in ["anthocyanin", "carotenoid"]:
                    state = (
                        row[f"{pathway}_module"]
                        if tissue == "flower"
                        else 0.2 * row.tf_leaf
                    )
                    plant_effect = rng.normal(0, 0.15)
                    for gene in range(6):
                        sample[f"{pathway}_{gene}"] = (
                            6 + state + plant_effect + rng.normal(0, 0.3)
                        )
                rna.append(sample)
            chemistry.append(
                dict(
                    species=tip,
                    plant=f"chemistry_{tip}_{rep}",
                    stage="colored bud",
                    log_anthocyanin=row.log_anthocyanin + rng.normal(0, 0.12),
                    log_carotenoid=row.log_carotenoid + rng.normal(0, 0.12),
                )
            )
            images.append(
                dict(
                    species=tip,
                    plant=f"image_{tip}_{rep}",
                    stage="colored bud",
                    color_a=row.color_a + rng.normal(0, 1),
                    color_b=row.color_b + rng.normal(0, 1),
                )
            )
    return FlowerPigmentExample(
        tree,
        population,
        pd.DataFrame(rna),
        pd.DataFrame(chemistry),
        pd.DataFrame(images),
        pd.DataFrame(annotation),
        dict(
            mechanism=mechanism,
            lambda_=0.7,
            module_coefficients=coefficients,
            module_covariance=np.array([[0.16, 0.04], [0.04, 0.16]]),
            pigment_coefficients=pigment_coefficients,
            color_coefficients=color_coefficients,
            shifts=chosen,
            threshold=(float(tau[0]) if tau[0] == tau[1] else tau.copy())
            if mechanism in {"threshold", "sigmoid"}
            else None,
            cutoffs=tau.copy() if mechanism in {"threshold", "sigmoid"} else None,
            widths=width.copy() if mechanism == "sigmoid" else None,
            expression_noise=expression_noise,
            expression_units="synthetic normalized log expression",
            matched_assays=False,
        ),
    )
