"""Labeled assay observations and sufficient statistics for hierarchical PGLS."""

import hashlib
import json
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
import pandas as pd
from patsy import PatsyError, dmatrix

from toytree.pcm.src._shared.validation import validate_finite_float
from toytree.pcm.src.regression._pgls_gaussian import prepare_regression
from toytree.utils import ToytreeError


def labels(values, name):
    """Require a nonempty sequence of distinct, nonempty strings."""
    if isinstance(values, str):
        values = [values]
    try:
        result = tuple(values)
    except TypeError as exc:
        raise ToytreeError(f"{name} must be a sequence of labels.") from exc
    if (
        not result
        or len(set(result)) != len(result)
        or any(not isinstance(v, str) or not v.strip() for v in result)
    ):
        raise ToytreeError(f"{name} must contain unique nonempty labels.")
    return result


def spd(value, names, name):
    """Validate, align and copy a strictly positive definite covariance."""
    if isinstance(value, pd.DataFrame):
        if (
            not value.index.is_unique
            or not value.columns.is_unique
            or set(value.index) != set(names)
            or set(value.columns) != set(names)
        ):
            raise ToytreeError(f"{name} covariance labels must match traits.")
        value = value.loc[list(names), list(names)]
    if np.iscomplexobj(value):
        raise ToytreeError(f"{name} must be real.")
    try:
        value = np.asarray(value, float)
        if (
            value.shape != (len(names), len(names))
            or not np.isfinite(value).all()
            or not np.allclose(value, value.T, atol=0, rtol=1e-10)
        ):
            raise ValueError()
        value = (value + value.T) / 2
        np.linalg.cholesky(value)
    except (TypeError, ValueError, np.linalg.LinAlgError) as exc:
        raise ToytreeError(
            f"{name} must be finite symmetric positive definite."
        ) from exc
    return value.copy()


@dataclass
class AssayData:
    """Frozen numerical snapshot; missing observations remain explicit masks."""

    tips: tuple
    predictors: tuple
    responses: tuple
    columns: tuple
    kernel: np.ndarray
    height: float
    design: np.ndarray
    center: np.ndarray
    scale: np.ndarray
    assays: dict
    groups: list
    values: np.ndarray
    obs_tip: np.ndarray
    obs_trait: np.ndarray
    masks: dict
    counts: pd.DataFrame
    unobserved_tips: tuple
    mode: str
    fingerprint: str

    @property
    def traits(self):
        return self.predictors + self.responses


def prepare_assays(
    tree,
    responses,
    predictors,
    observations,
    assay_spec,
    covariates=None,
    formula="~1",
    error_cov=None,
    standardization=None,
):
    """Validate assay tables, mask NaNs and compress identical replicate patterns.

    A sample ID identifies one multivariate specimen within an assay. Repeated
    IDs are errors, including across species; identities across assays are never
    paired. Each trait belongs to exactly one assay. Known-error blocks describe
    each supplied row (typically a species mean), not biological plant variance.
    """
    predictors = labels(predictors, "predictors")
    responses = labels(responses, "responses")
    traits = predictors + responses
    if len(set(traits)) != len(traits) or set(traits) & {
        "species",
        "sample",
        "Intercept",
    }:
        raise ToytreeError(
            "Predictors/responses must be disjoint and avoid reserved labels."
        )
    if not isinstance(observations, Mapping) or not isinstance(assay_spec, Mapping):
        raise ToytreeError("observations and assay_spec must be assay mappings.")
    if not observations or set(observations) != set(assay_spec):
        raise ToytreeError(
            "observations and assay_spec must name exactly the same assays."
        )
    if any(not isinstance(k, str) or not k.strip() for k in observations):
        raise ToytreeError("Assay names must be nonempty strings.")
    tips = tuple(tree.get_tip_labels())
    dummy = pd.DataFrame({"__response": np.zeros(len(tips))}, index=tips)
    geometry = prepare_regression(tree, ["__response"], "~1", dummy)
    if not isinstance(formula, str) or not formula.strip().startswith("~"):
        raise ToytreeError("formula must be RHS-only for fixed nuisance covariates.")
    if covariates is None:
        covariates = pd.DataFrame(index=tips)
    if (
        not isinstance(covariates, pd.DataFrame)
        or not covariates.index.is_unique
        or set(covariates.index) != set(tips)
        or not covariates.columns.is_unique
    ):
        raise ToytreeError("covariates must be uniquely indexed by every tree tip.")
    if set(covariates.columns) & set(traits):
        raise ToytreeError("Latent traits cannot appear in fixed covariates.")
    try:
        fixed = dmatrix(
            formula,
            covariates.loc[list(tips)],
            NA_action="raise",
            return_type="dataframe",
        )
    except (PatsyError, ValueError, TypeError) as exc:
        raise ToytreeError(f"Invalid fixed-covariate formula: {exc}") from exc
    design = fixed.to_numpy(float)
    if (
        "Intercept" not in fixed
        or not np.isfinite(design).all()
        or np.linalg.matrix_rank(design) != design.shape[1]
        or design.shape[1] + len(predictors) >= len(tips)
        or set(fixed.columns) & set(traits)
    ):
        raise ToytreeError(
            "Fixed design needs an intercept, full rank, and fewer columns than tips."
        )
    center, scale = np.zeros(len(traits)), np.ones(len(traits))
    if standardization is not None:
        if not isinstance(standardization, Mapping) or set(standardization) != set(
            traits
        ):
            raise ToytreeError(
                "standardization must give (center, scale) for every latent trait."
            )
        try:
            cs = np.array([standardization[t] for t in traits], float)
            if (
                cs.shape != (len(traits), 2)
                or not np.isfinite(cs).all()
                or np.any(cs[:, 1] <= 0)
            ):
                raise ValueError()
            center, scale = cs.T.copy()
        except (TypeError, ValueError) as exc:
            raise ToytreeError(
                "Standardization centers must be finite and scales positive."
            ) from exc
    if error_cov is not None and (
        not isinstance(error_cov, Mapping) or set(error_cov) != set(observations)
    ):
        raise ToytreeError("error_cov must name every assay.")
    assays, masks, groups, seen = {}, {}, [], []
    counts = np.zeros((len(tips), len(traits)), int)
    for name in sorted(observations):
        spec = assay_spec[name]
        if (
            not isinstance(spec, Mapping)
            or set(spec) - {"traits", "covariance", "pooling"}
            or "traits" not in spec
        ):
            raise ToytreeError(
                "Each assay_spec needs traits and optional covariance/pooling."
            )
        names = labels(spec["traits"], f"{name} traits")
        if not set(names) <= set(traits):
            raise ToytreeError("Assay traits must be declared predictors or responses.")
        seen.extend(names)
        inds = np.array([traits.index(t) for t in names])
        covariance = spec.get("covariance", "diagonal")
        pooling = validate_finite_float(spec.get("pooling", 0.35), "pooling")
        if (
            covariance not in ("diagonal", "correlated")
            or isinstance(pooling, (bool, np.bool_))
            or not np.isscalar(pooling)
            or not np.isfinite(pooling)
            or pooling < 0
        ):
            raise ToytreeError(
                "Use diagonal/correlated covariance and nonnegative log-SD pooling."
            )
        frame = observations[name]
        if (
            not isinstance(frame, pd.DataFrame)
            or not frame.columns.is_unique
            or not set(["species", "sample", *names]) <= set(frame.columns)
            or frame.empty
        ):
            raise ToytreeError(
                "Each assay needs a nonempty table with species, sample, and traits."
            )
        frame = frame.loc[:, ["species", "sample", *names]].copy()
        for label in ["species", "sample"]:
            if (
                frame[label]
                .map(lambda x: not isinstance(x, str) or not x.strip())
                .any()
            ):
                raise ToytreeError(
                    "Species and sample identifiers must be nonempty strings."
                )
        if not frame["sample"].is_unique or not set(frame.species) <= set(tips):
            raise ToytreeError(
                "Sample IDs must be unique within an assay; species must match tips."
            )
        frame = frame.sort_values(["species", "sample"]).reset_index(drop=True)
        for trait in names:
            if (
                not pd.api.types.is_numeric_dtype(frame[trait])
                or pd.api.types.is_bool_dtype(frame[trait])
                or np.iscomplexobj(frame[trait])
            ):
                raise ToytreeError(
                    "Traits must be continuous real numeric measurements."
                )
        raw = frame[list(names)].to_numpy(float)
        if np.isinf(raw).any():
            raise ToytreeError(
                "Infinite measurements are invalid; use NaN for missing observations."
            )
        values = (raw - center[inds]) / scale[inds]
        masks[name] = frame[["species", "sample"]].join(
            pd.DataFrame(np.isfinite(raw), columns=names)
        )
        for i, tip in enumerate(frame.species):
            counts[tips.index(tip), inds] += np.isfinite(values[i])
        assays[name] = dict(
            traits=names, indices=inds, covariance=covariance, pooling=float(pooling)
        )
        if error_cov is not None:
            blocks = error_cov[name]
            if not isinstance(blocks, Mapping) or set(blocks) != set(frame["sample"]):
                raise ToytreeError(
                    "Known-error assays need one labeled block per sample ID."
                )
        grouped = {}
        for i, row in frame.iterrows():
            keep = np.flatnonzero(np.isfinite(values[i]))
            if error_cov is not None:
                # Validate even fully masked rows. Never substitute missing covariance.
                block = blocks[row["sample"]]
                if not isinstance(block, pd.DataFrame):
                    raise ToytreeError(
                        "Known observation covariances require labeled DataFrames."
                    )
                block = spd(block, names, f'{name}/{row["sample"]}') / np.outer(
                    scale[inds], scale[inds]
                )
            if not len(keep):
                continue
            ti = tips.index(row.species)
            key = (ti, tuple(keep), row["sample"] if error_cov is not None else None)
            grouped.setdefault(key, []).append(
                (
                    values[i, keep],
                    block[np.ix_(keep, keep)] if error_cov is not None else None,
                )
            )
        for (ti, keep, _), records in grouped.items():
            array = np.array([x[0] for x in records])
            mean = array.mean(0)
            centered = array - mean
            groups.append(
                dict(
                    assay=name,
                    tip=ti,
                    local=np.array(keep),
                    traits=inds[list(keep)],
                    count=len(array),
                    value=mean,
                    scatter=centered.T @ centered,
                    known_error=records[0][1],
                )
            )
    if len(seen) != len(traits) or set(seen) != set(traits):
        raise ToytreeError("Each predictor/response must belong to exactly one assay.")
    if np.any((counts > 0).sum(0) < 3):
        raise ToytreeError(
            "Every trait requires observations from at least three species."
        )
    if error_cov is None:
        for j in range(len(traits)):
            if np.sum(np.maximum(counts[:, j] - 1, 0)) < 2:
                raise ToytreeError(
                    "Within-population variance requires replicated observations."
                )
    groups.sort(
        key=lambda g: (g["tip"], g["assay"], tuple(g["local"]), tuple(g["value"]))
    )
    values = np.concatenate([g["value"] for g in groups])
    obs_tip = np.concatenate([np.repeat(g["tip"], len(g["traits"])) for g in groups])
    obs_trait = np.concatenate([g["traits"] for g in groups])
    if len(values) > 800:
        raise ToytreeError(
            "Dense hierarchical inference supports at most 800 compressed observations."
        )
    config = dict(
        tips=tips,
        traits=traits,
        columns=list(fixed.columns),
        formula=formula,
        assays=assays,
        mode="summary" if error_cov is not None else "replicate",
    )
    digest = hashlib.sha256(
        json.dumps(config, sort_keys=True, default=lambda x: x.tolist()).encode()
    )
    for array in [
        geometry.kernel,
        design,
        center,
        scale,
        values,
        obs_tip,
        obs_trait,
        counts,
    ]:
        digest.update(np.ascontiguousarray(array).tobytes())
    for group in groups:
        digest.update(group["scatter"].tobytes())
        digest.update(str(group["count"]).encode())
        if group["known_error"] is not None:
            digest.update(group["known_error"].tobytes())
    return AssayData(
        tips,
        predictors,
        responses,
        tuple(fixed.columns) + predictors,
        geometry.kernel,
        geometry.height,
        design,
        center,
        scale,
        assays,
        groups,
        values,
        obs_tip,
        obs_trait,
        masks,
        pd.DataFrame(counts, index=tips, columns=traits),
        tuple(np.array(tips)[counts.sum(1) == 0]),
        config["mode"],
        digest.hexdigest(),
    )
