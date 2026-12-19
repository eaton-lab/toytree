"""Execution-only ancestral-state preflight, using shared scientific validators."""

import re


def validate_options(args):
    """Reject argument-only failures before tree reads, fitting, or storage writes."""
    import numpy as np

    from toytree.pcm.src._shared._inference_utils import positive_float, validate_bounds
    from toytree.pcm.src._shared.validation import (
        get_rng,
        validate_finite_float,
        validate_positive_int,
        validate_state_labels,
    )
    from toytree.utils import ToytreeError

    if getattr(args, "list", False) or getattr(args, "json", False):
        raise ValueError("--list and --json are discovery options; omit the method")
    if args.prefix is not None and not re.fullmatch(
        r"[A-Za-z][A-Za-z0-9_]*", args.prefix
    ):
        raise ValueError(
            (
                "--prefix must start with a letter and contain only letters, "
                "digits, or underscores"
            )
        )
    for key in ("feature", "regime", "y_stderr", "formula"):
        value = getattr(args, key, None)
        if value is not None and not value.strip():
            raise ValueError(f"--{key.replace('_', '-')} must be nonempty")
    features = getattr(args, "features", None)
    if features is not None and (
        len(set(features)) != len(features) or any(not x.strip() for x in features)
    ):
        raise ValueError("--features must contain distinct nonempty names")
    for key in (
        "nstates",
        "nhidden",
        "nstarts",
        "max_iter",
        "njobs",
        "checkpoint_interval",
    ):
        value = getattr(args, key, None)
        if value is not None:
            validate_positive_int(value, key)
    if getattr(args, "nstates", 2) < 2:
        raise ToytreeError("nstates must be at least two")
    if getattr(args, "seed", None) is not None:
        get_rng(args.seed)
    for key in ("root_state", "optimum", "lambda_"):
        value = getattr(args, key, None)
        if value is not None:
            validate_finite_float(value, key)
    if getattr(args, "lambda_", None) is not None and args.lambda_ < 0:
        raise ToytreeError(
            "lambda must be nonnegative; its upper bound depends on the tree"
        )
    for key in ("epsilon", "alpha"):
        value = getattr(args, key, None)
        if value is not None:
            positive_float(value, key)
    for key in ("bounds_alpha", "bounds_r", "bounds_rates"):
        value = getattr(args, key, None)
        if value is not None:
            validate_bounds(value, key, nonnegative=key != "bounds_r")
    labels = getattr(args, "state_labels", None)
    if labels is not None:
        validate_state_labels(labels, getattr(args, "nstates", len(labels)))
    names = getattr(args, "hidden_names", None)
    if names is not None:
        validate_state_labels(names, args.nhidden)
    roots = getattr(args, "root_states", None)
    if roots is not None:
        if len(roots) != len(features):
            raise ValueError("--root-states must match --features length")
        for value in roots:
            validate_finite_float(value, "root_states")
    prior = getattr(args, "root_prior", None)
    if prior is not None:
        if prior == ["stationary"]:
            if args.method == "ctmc":
                raise ValueError(
                    "stationary root priors require hidden-ctmc or correlated-ctmc"
                )
        else:
            try:
                values = np.asarray(prior, dtype=float)
            except ValueError as exc:
                raise ValueError("--root-prior requires numeric probabilities") from exc
            count = (
                4
                if args.method == "correlated-ctmc"
                else args.nstates * getattr(args, "nhidden", 1)
            )
            if args.method == "ctmc":
                # Keep the public CTMC tolerance; compound models are stricter.
                valid = (
                    values.shape == (count,)
                    and np.isfinite(values).all()
                    and (values >= 0).all()
                    and np.isclose(values.sum(), 1)
                )
                if not valid:
                    raise ValueError(
                        f"--root-prior requires {count} finite nonnegative "
                        "probabilities summing to 1"
                    )
            else:
                from toytree.pcm.src.discrete._ctmc_fit import root_specification

                root_specification(values, count)
    explicit = getattr(args, "_explicit", set())
    model = getattr(args, "model", None)
    for key, allowed in (
        ("bounds_alpha", "OU"),
        ("bounds_r", "EB"),
        ("selection", "OU"),
    ):
        if key in explicit and model != allowed:
            raise ValueError(f"--{key.replace('_', '-')} requires --model {allowed}")
    if args.method == "continuous-regime":
        from toytree.pcm.src.continuous.fit_continuous_regime_ml import _sharing

        _sharing(model, args.shared)
    if args.method == "threshold":
        from toytree.pcm.src.threshold._threshold_controls import (
            budget_controls,
            execution_controls,
        )
        from toytree.pcm.src.threshold._threshold_model import cutpoints
        from toytree.pcm.src.threshold._threshold_sampler import sampling_controls

        sampling_controls(args.nchains, args.nsteps, args.burnin, args.thin)
        execution_controls(
            args.njobs,
            args.checkpoint_interval,
            args.resume,
            args.storage_path,
            args.seed,
        )
        budget_controls(
            args.nsteps,
            args.burnin,
            args.max_steps,
            args.extension_steps,
            args.max_probability_mcse,
            args.storage_path,
        )
        if args.thresholds is not None:
            cutpoints(args.thresholds, nstates=args.nstates, standardized=True)
        if args.root_state is not None and args.root_model is not None:
            raise ValueError("Use either --root-state or --root-model")
        if model == "BM" and (
            any(
                getattr(args, key) is not None for key in ("alpha", "optimum", "regime")
            )
            or args.root_model == "optimum"
        ):
            raise ValueError("OU controls require --model OU")
