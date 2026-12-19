"""Experimental nonlinear PGLS with independent assays and uncertain means.

The explicit latent sampler is deliberately separate from affine Gaussian
marginalization. Predictive scores, posterior intervals and bootstrap p-values
have different interpretations and are never combined into model probabilities.
"""

import copy
import hashlib
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._bayesian_nuts import summarize_coordinates
from toytree.pcm.src._shared.validation import get_rng, validate_positive_int
from toytree.utils import ToytreeError

from ._nonlinear_checkpoint import (
    compatible,
    environment,
    load_checkpoint,
    save_checkpoint,
)
from ._pgls_hierarchical_model import HierarchicalAdapter
from ._pgls_nonlinear_sampler import LatentCurveSampler
from .pgls_curve import _bounds
from .pgls_hierarchical import _prepare_adapter

__all__ = [
    "pgls_nonlinear_hierarchical",
    "PCMNonlinearHierarchicalResult",
    "resume_pgls_nonlinear",
]


def _original_draw(model, current):
    data = model.data
    p = model.p
    f = model.f
    out, _ = model.decode(current["state"])
    cz, cy = data.center[:p], data.center[p:]
    sz, sy = data.scale[:p], data.scale[p:]
    beta = out["beta"].copy() * sy
    # Nuisances are affine; the nonlinear amplitude is invariant to Z units.
    for k in range(p):
        if k or model.shape == "linear":
            beta[f + k] /= sz[k]
    if "Intercept" in data.columns[:f]:
        idx = data.columns.index("Intercept")
        beta[idx] += cy
        for k in range(p):
            if k or model.shape == "linear":
                beta[idx] -= cz[k] * beta[f + k]
    draw = dict(
        beta=beta,
        population=np.column_stack([current["Z"], current["Y"]]) * data.scale
        + data.center,
        predictor_mean=out["predictor_mean"] * sz + cz,
        predictor_cov=out["predictor_cov"] * np.outer(sz, sz),
        residual_cov=out["residual_cov"] * np.outer(sy, sy),
        lambda_=out["lambda"],
    )
    for assay, cov in out["within_cov"].items():
        scale = data.scale[list(data.assays[assay]["indices"])]
        draw["within_cov:" + assay] = cov * scale[:, None] * scale[None, :]
    if model.shape != "linear":
        draw["cutoff"] = current["tau"] * sz[0] + cz[0]
        draw["above"] = (current["Z"][:, 0, None] > current["tau"]).astype(float)
        draw["occupancy"] = draw["above"].sum(axis=0)
        if len(current["tau"]) == 2:
            draw["cutoff_difference"] = np.diff(draw["cutoff"])[0]
    if model.shape == "sigmoid":
        draw["width"] = current["widths"] * sz[0]
    return draw


@dataclass
class PCMNonlinearHierarchicalResult:
    """Chain-preserving draws in original units; posterior intervals are not MCSEs.

    ``complete`` only means all requested sweeps finished. ``converged`` also
    requires rank R-hat <=1.01 and bulk/tail ESS >=400, including allocation
    diagnostics. Passing these checks is not SBC or calibration evidence.
    """

    draws: dict
    specification: dict
    diagnostics: pd.DataFrame
    failures: pd.DataFrame
    complete: bool
    converged: bool
    seconds: float
    _checkpoint: dict = field(repr=False)

    @property
    def retained_tips(self):
        """Return the species order used for population draws."""
        return self._checkpoint["data"].tips

    def population_summary(self):
        """Summarize population means and 95% equal-tail credible intervals."""
        a = self.draws["population"]
        data = self._checkpoint["data"]
        index = pd.MultiIndex.from_product(
            [data.tips, data.traits], names=["species", "trait"]
        )
        flat = a.reshape(-1, len(index))
        return pd.DataFrame(
            {
                "mean": flat.mean(0),
                "lower": np.quantile(flat, 0.025, axis=0),
                "upper": np.quantile(flat, 0.975, axis=0),
            },
            index=index,
        )

    def allocation_probabilities(self):
        """Return posterior probabilities above each cutoff by species."""
        if "above" not in self.draws:
            raise ToytreeError("Linear models have no cutoff allocation.")
        a = self.draws["above"].mean(axis=(0, 1))
        columns = (
            ["shared"] if a.shape[1] == 1 else list(self._checkpoint["data"].responses)
        )
        return pd.DataFrame(a, index=self.retained_tips, columns=columns)

    def joint_jump_sign_probabilities(self):
        """Return joint amplitude-sign probabilities across responses."""
        data = self._checkpoint["data"]
        a = self.draws["beta"][:, :, data.design.shape[1], :]
        return pd.Series(
            {
                "all_positive": np.mean((a > 0).all(axis=-1)),
                "all_negative": np.mean((a < 0).all(axis=-1)),
                "first_positive_second_negative": np.mean(
                    (a[..., 0] > 0) & (a[..., 1] < 0)
                )
                if a.shape[-1] == 2
                else np.nan,
                "first_negative_second_positive": np.mean(
                    (a[..., 0] < 0) & (a[..., 1] > 0)
                )
                if a.shape[-1] == 2
                else np.nan,
            }
        )

    def cutoff_equivalence(self, tolerance):
        """Evaluate practical cutoff equivalence at a caller-supplied tolerance."""
        if "cutoff_difference" not in self.draws:
            raise ToytreeError(
                "Fit separate cutoffs to assess their practical equivalence."
            )
        if not np.isscalar(tolerance) or not np.isfinite(tolerance) or tolerance <= 0:
            raise ToytreeError(
                "Supply a positive scientifically meaningful tolerance "
                "in predictor units."
            )
        return float(np.mean(np.abs(self.draws["cutoff_difference"]) <= tolerance))

    def save_checkpoint(self, path):
        """Save trusted local state and random streams for exact continuation."""
        save_checkpoint(self._checkpoint, path)

    def continue_sampling(self, num_samples=2000, checkpoint_path=None):
        """Append sweeps without warmup or tuning changes; preserve every chain."""
        checkpoint = copy.deepcopy(self._checkpoint)
        checkpoint["target_samples"] += validate_positive_int(
            num_samples, "num_samples"
        )
        return _run(checkpoint, checkpoint_path)


def _source_hashes():
    folder = Path(__file__).parent
    names = [
        "pgls_nonlinear_hierarchical.py",
        "_pgls_nonlinear_sampler.py",
        "_pgls_hierarchical_model.py",
        "_pgls_hierarchical_data.py",
        "_pgls_gaussian.py",
        "pgls_hierarchical.py",
        "pgls_curve.py",
        "_nonlinear_checkpoint.py",
    ]
    return {
        name: hashlib.sha256((folder / name).read_bytes()).hexdigest() for name in names
    }


def _same_settings(left, right):
    """Compare values, independent of pickle memoization and array strides."""
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(
            _same_settings(left[k], right[k]) for k in left
        )
    if isinstance(left, (tuple, list)) and isinstance(right, (tuple, list)):
        return len(left) == len(right) and all(
            _same_settings(a, b) for a, b in zip(left, right)
        )
    return bool(np.array_equal(left, right))


def resume_pgls_nonlinear(path, num_samples=0, checkpoint_path=None):
    """Resume a TRUSTED local checkpoint. Never load pickle from an untrusted source.

    Zero additional samples finishes an interrupted target. Positive values
    extend the original target. Completed runs resume exactly at saved streams.
    """
    checkpoint = load_checkpoint(path)
    if checkpoint.get("format") != "toytree-nonlinear-v1":
        raise ToytreeError("Unsupported checkpoint.")
    if num_samples:
        checkpoint["target_samples"] += validate_positive_int(
            num_samples, "num_samples"
        )
    return _run(checkpoint, checkpoint_path or path)


def _run(checkpoint, checkpoint_path=None):
    if not compatible(checkpoint, _source_hashes()):
        raise ToytreeError(
            "Sampler source or environment changed since checkpoint; exact continuation is "
            "unavailable. Preserve the old environment or start a new run."
        )
    cfg = checkpoint["config"]
    data = checkpoint["data"]
    adapter = HierarchicalAdapter(
        data,
        cfg["priors"],
        cfg["fixed"],
        cfg["lambda_"],
        cfg["lambda_bounds"],
        cfg["predictor_lambda"],
    )
    model = LatentCurveSampler(
        adapter,
        cfg["shape"],
        cfg["cutoffs"],
        cfg["standardized_bounds"],
        cfg["standardized_width_prior"],
    )
    start = time.monotonic()
    for chain, record in enumerate(checkpoint["chains"]):
        rng = np.random.default_rng()
        rng.bit_generator.state = record["rng"]
        before = copy.deepcopy(rng.bit_generator.state)
        try:
            if record["current"] is None:
                record["current"] = model.initialize(rng)
            while (
                record["warmup"] < cfg["warmup_steps"]
                or len(record["draws"]) < checkpoint["target_samples"]
            ):
                # Transactional sweep: failed proposals cannot corrupt the saved state.
                before = copy.deepcopy(rng.bit_generator.state)
                current = model.sweep(copy.deepcopy(record["current"]), rng)
                draw = (
                    None
                    if record["warmup"] < cfg["warmup_steps"]
                    else _original_draw(model, current)
                )
                record["current"] = current
                if draw is None:
                    record["warmup"] += 1
                else:
                    record["draws"].append(draw)
                record["rng"] = copy.deepcopy(rng.bit_generator.state)
                if (
                    checkpoint_path
                    and (record["warmup"] + len(record["draws"])) % 250 == 0
                ):
                    save_checkpoint(checkpoint, checkpoint_path)
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            checkpoint["failures"].append(
                dict(
                    chain=chain,
                    warmup=record["warmup"],
                    retained=len(record["draws"]),
                    error=str(exc),
                )
            )
            record["rng"] = before
    checkpoint["seconds"] += time.monotonic() - start
    if checkpoint_path:
        save_checkpoint(checkpoint, checkpoint_path)
    lengths = [len(c["draws"]) for c in checkpoint["chains"]]
    complete = all(n == checkpoint["target_samples"] for n in lengths)
    # Unequal chain lengths remain in checkpoint; only balanced prefix is summarized.
    length = min(lengths)
    draws = {}
    if length:
        for key in checkpoint["chains"][0]["draws"][0]:
            draws[key] = np.stack(
                [
                    np.stack([d[key] for d in c["draws"][:length]])
                    for c in checkpoint["chains"]
                ]
            )
    diagnostic_draws = {
        k: v for k, v in draws.items() if not k.startswith("within_cov:") or v.size
    }
    diagnostics = (
        summarize_coordinates(diagnostic_draws)
        if length >= 6 and len(lengths) >= 2
        else pd.DataFrame()
    )
    # Fixed parameters and constant allocation coordinates are displayed but do not
    # establish mode mixing. A constant allocation is flagged separately below.
    good = False
    if len(diagnostics):
        active = []
        for _, row in diagnostics.iterrows():
            if row.block in ("above", "occupancy"):
                continue
            values = draws[row.block][(slice(None), slice(None)) + row["index"]]
            # Known fixed coordinates are excluded; nonconstant diagnostic failures
            # must never disappear through dropna and produce a false pass.
            if np.ptp(values) > 0:
                active.append(row)
        continuous = pd.DataFrame(active)
        good = bool(
            len(continuous)
            and np.isfinite(continuous[["rhat", "ess_bulk", "ess_tail"]]).all().all()
            and (continuous.rhat <= 1.01).all()
            and (continuous[["ess_bulk", "ess_tail"]] >= 400).all().all()
        )
        if "occupancy" in draws:
            alloc = diagnostics[diagnostics.block == "occupancy"]
            good &= bool(
                alloc.rhat.notna().all()
                and (alloc.rhat <= 1.01).all()
                and (alloc.ess_bulk >= 400).all()
            )
    spec = copy.deepcopy(cfg)
    spec.update(
        experimental=True,
        observation_mode=data.mode,
        normalization_height=data.height,
        measurement_center=dict(zip(data.traits, data.center)),
        measurement_scale=dict(zip(data.traits, data.scale)),
        response_names=data.responses,
        predictor_names=data.predictors,
        requested_samples=checkpoint["target_samples"],
        retained_per_chain=lengths,
        note="Numerical tests, convergence, SBC and biological discrimination "
        "are separate validation gates.",
    )
    return PCMNonlinearHierarchicalResult(
        draws,
        spec,
        diagnostics,
        pd.DataFrame(checkpoint["failures"]),
        complete,
        bool(complete and good),
        checkpoint["seconds"],
        checkpoint,
    )


@add_subpackage_method(PhyloCompAPI)
def pgls_nonlinear_hierarchical(
    tree,
    responses,
    predictor,
    observations,
    *,
    assay_spec,
    shape="step",
    cutoffs="shared",
    cutoff_bounds=None,
    width_prior=None,
    nuisance_predictors=(),
    covariates=None,
    formula="~1",
    error_cov=None,
    standardization=None,
    lambda_=None,
    lambda_bounds=(0.0, 1.0),
    predictor_lambda=1.0,
    priors=None,
    fixed=None,
    num_chains=4,
    num_samples=2000,
    warmup_steps=1000,
    seed=None,
    checkpoint_path=None,
    resume=False,
):
    """Fit a latent linear, step or sigmoid relationship to independent assays.

    ``predictor`` names one focal uncertain expression mean. Additional uncertain
    ``nuisance_predictors`` enter affinely. Assay tables, masks, covariance,
    partial pooling, proper priors and explicit standardization follow
    :func:`pgls_hierarchical`. Each table row is one specimen; identifiers from
    different assays never imply pairing. Supplied ``error_cov`` blocks describe
    mean errors, not individual-specimen variance.

    Nonlinear fits require uniform ``cutoff_bounds`` in original predictor units.
    ``width_prior=(median, log_sd)`` is lognormal in original units; default median
    is one quarter of the cutoff span and log_sd is 1. Width spans the sigmoid's
    10--90 percent transition. Shared locations still allow separate widths.
    Separate locations initially require exactly two responses. No minimum
    latent group size is imposed. Empty regimes and weak jumps are allowed.

    Updates use conditional Gaussian responses/coefficients, exact truncated
    Gaussian mixtures for hard-step focal means, exact cutoff interval masses,
    global elliptical slice predictor moves, and scalar slice covariance updates.
    Tuning is fixed throughout. Checkpoints retain every chain and random stream.
    With ``resume=True``, an existing checkpoint is reused only after matching
    data, priors, settings, chain count, and source hashes. ``num_samples`` is
    then a total target, and the stored random streams supersede ``seed``.
    Parameter draws and cutoff credible intervals do not imply model probabilities.
    This backend is experimental pending the declared simulation calibration.
    """
    if shape not in ("linear", "step", "sigmoid"):
        raise ToytreeError("Unknown shape.")
    if cutoffs not in ("shared", "response_specific"):
        raise ToytreeError("Unknown cutoff structure.")
    if not isinstance(predictor, str):
        raise ToytreeError("One focal predictor label is required.")
    if isinstance(nuisance_predictors, str):
        nuisance_predictors = [nuisance_predictors]
    adapter = _prepare_adapter(
        tree,
        responses,
        [predictor, *nuisance_predictors],
        observations,
        assay_spec,
        covariates,
        formula,
        error_cov,
        standardization,
        lambda_,
        lambda_bounds,
        predictor_lambda,
        priors,
        fixed,
    )
    if cutoffs == "response_specific" and adapter.q != 2:
        raise ToytreeError("Separate cutoffs require two responses.")
    if shape == "linear" and cutoffs != "shared":
        raise ToytreeError("Linear models have no separate cutoffs.")
    bounds = None
    wp = None
    cb = None
    original_wp = None
    if shape != "linear":
        cb = _bounds(cutoff_bounds, "cutoff_bounds")
        bounds = tuple((np.array(cb) - adapter.data.center[0]) / adapter.data.scale[0])
    if shape == "sigmoid":
        original_wp = (
            ((cb[1] - cb[0]) / 4, 1.0) if width_prior is None else tuple(width_prior)
        )
        if (
            len(original_wp) != 2
            or not np.isfinite(original_wp).all()
            or min(original_wp) <= 0
        ):
            raise ToytreeError(
                "width_prior requires a positive median and log-scale SD."
            )
        wp = (np.log(original_wp[0] / adapter.data.scale[0]), original_wp[1])
    chains = validate_positive_int(num_chains, "num_chains")
    samples = validate_positive_int(num_samples, "num_samples")
    if (
        isinstance(warmup_steps, bool)
        or int(warmup_steps) != warmup_steps
        or warmup_steps < 0
    ):
        raise ToytreeError("warmup_steps must be a nonnegative integer.")
    config = dict(
        shape=shape,
        cutoffs=cutoffs,
        cutoff_bounds=cb,
        width_prior=original_wp,
        standardized_bounds=bounds,
        standardized_width_prior=wp,
        priors=adapter.priors,
        fixed=adapter.fixed,
        lambda_=adapter.lambda_,
        lambda_bounds=adapter.bounds,
        predictor_lambda=adapter.predictor_lambda,
        warmup_steps=int(warmup_steps),
    )
    if not isinstance(resume, (bool, np.bool_)):
        raise ToytreeError("resume must be a boolean.")
    if resume and checkpoint_path is None:
        raise ToytreeError("resume=True requires an explicit checkpoint_path.")
    if resume and Path(checkpoint_path).exists():
        checkpoint = load_checkpoint(checkpoint_path)
        if (
            checkpoint.get("format") != "toytree-nonlinear-v1"
            or checkpoint["data"].fingerprint != adapter.data.fingerprint
            or not _same_settings(checkpoint["config"], config)
            or len(checkpoint["chains"]) != chains
        ):
            raise ToytreeError(
                "Checkpoint data, priors, settings or chain count differ."
            )
        if samples < max(len(c["draws"]) for c in checkpoint["chains"]):
            raise ToytreeError("A resumed target cannot discard retained draws.")
        checkpoint["target_samples"] = samples
        return _run(checkpoint, checkpoint_path)
    seed_material = get_rng(seed).integers(0, 2**32, size=4, dtype=np.uint32)
    streams = np.random.SeedSequence(seed_material).spawn(chains)
    checkpoint = dict(
        format="toytree-nonlinear-v1",
        seed_material=seed_material.tolist(),
        data=adapter.data,
        config=config,
        source_hashes=_source_hashes(),
        environment=environment(),
        target_samples=samples,
        seconds=0.0,
        failures=[],
        chains=[],
    )
    for stream in streams:
        rng = np.random.default_rng(stream)
        checkpoint["chains"].append(
            dict(
                current=None,
                rng=copy.deepcopy(rng.bit_generator.state),
                warmup=0,
                draws=[],
            )
        )
    return _run(checkpoint, checkpoint_path)
