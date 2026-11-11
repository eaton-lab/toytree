"""Tree-independent threshold execution contracts shared with CLI preflight."""

import os

from toytree.pcm.src._shared.validation import (
    validate_bool,
    validate_finite_float,
    validate_positive_int,
)
from toytree.utils import ToytreeError


def execution_controls(njobs, checkpoint_interval, resume, storage_path, seed):
    """Validate worker and persistent-run settings without opening storage."""
    njobs = validate_positive_int(njobs, "njobs")
    checkpoint_interval = validate_positive_int(
        checkpoint_interval, "checkpoint_interval"
    )
    resume = validate_bool(resume, "resume")
    if resume and (storage_path is None or seed is not None):
        raise ToytreeError(
            (
                "resume=True requires storage_path and seed=None; saved RNG states "
                "are reused."
            )
        )
    if storage_path is not None and not isinstance(storage_path, (str, os.PathLike)):
        raise ToytreeError("storage_path must be a directory path or None.")
    if isinstance(storage_path, str) and not storage_path.strip():
        raise ToytreeError("storage_path must be a nonempty directory path.")
    return njobs, checkpoint_interval, resume


def budget_controls(
    nsteps, burnin, max_steps, extension_steps, max_probability_mcse, storage_path
):
    """Validate optional diagnostic extensions without starting any chains."""
    if max_steps is None:
        if extension_steps is not None or max_probability_mcse is not None:
            raise ToytreeError(
                "extension_steps and max_probability_mcse require max_steps."
            )
        return None, None
    maximum = validate_positive_int(max_steps, "max_steps")
    if maximum < nsteps:
        raise ToytreeError("max_steps must be at least nsteps.")
    interval = validate_positive_int(
        nsteps - burnin if extension_steps is None else extension_steps,
        "extension_steps",
    )
    if storage_path is None:
        raise ToytreeError("max_steps requires storage_path for resumable chains.")
    if max_probability_mcse is not None:
        value = validate_finite_float(max_probability_mcse, "max_probability_mcse")
        if not 0 < value < 0.5:
            raise ToytreeError("max_probability_mcse must lie between 0 and 0.5.")
    return maximum, interval
