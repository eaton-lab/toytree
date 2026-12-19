"""Lazy execution and publication for ``anc-state`` reconstruction methods."""

import json
import os
import shutil
import sys
import tempfile
from contextlib import ExitStack
from copy import deepcopy
from pathlib import Path

from ._anc_state_cli import METHODS


def _overlap(a, b):
    a, b = Path(a).resolve(), Path(b).resolve()
    return a == b or a in b.parents or b in a.parents


def _destinations(args):
    """Reject invalid destinations before potentially expensive inference."""
    output = args.output if args.output and str(args.output) != "-" else None
    results = args.results_dir
    storage = getattr(args, "storage_path", None)
    # Only existing local inputs are paths; never interpret inline trees or URLs.
    source = None
    if args.input and str(args.input) != "-":
        try:
            candidate = Path(args.input)
            if candidate.is_file():
                source = candidate
        except OSError:
            pass
    for path in (output, results):
        if path is not None:
            ancestor = path.parent
            while not ancestor.exists():
                ancestor = ancestor.parent
            if not ancestor.is_dir():
                raise ValueError(f"Output parent is not a directory: {ancestor}")
        if path is not None and path.is_symlink():
            raise ValueError(f"Output destination must not be a symlink: {path}")
    if output and output.exists() and not output.is_file():
        raise ValueError(f"Tree output must be a file: {output}")
    if (
        results
        and results.exists()
        and (not results.is_dir() or any(results.iterdir()))
    ):
        raise ValueError("--results-dir must be a new or empty directory")
    if source and any(path and _overlap(source, path) for path in (results, storage)):
        raise ValueError("Input must not overlap results or checkpoint storage")
    if results and output and _overlap(results, output):
        raise ValueError(
            (
                "--output and --results-dir must not overlap; the bundle "
                "already contains tree.nwk"
            )
        )
    if storage and any(path and _overlap(storage, path) for path in (output, results)):
        raise ValueError(
            "Checkpoint storage must not overlap result or tree output destinations"
        )
    return output, results


def _check_features(tree, mapping, overwrite):
    from toytree.pcm.src._shared.validation import validate_feature_name

    structural = {"name", "dist", "height", "idx", "up", "children", "support"}
    if len(set(mapping.values())) != len(mapping):
        raise ValueError("Reconstruction output feature names must be unique")
    for name in mapping.values():
        validate_feature_name(name)
        if name in structural or name.startswith("_"):
            raise ValueError(f"Cannot overwrite structural feature {name!r}")
        if name in set(tree.features) | set(tree.feature_metadata) and not overwrite:
            raise ValueError(
                f"Output feature {name!r} already exists; "
                "use --prefix or --overwrite-features"
            )


def _mapping(args, traits):
    if len(set(traits)) != len(traits):
        raise ValueError("Reconstruction traits must be unique")
    prefix = f"{args.prefix}_" if args.prefix is not None else ""
    return {
        f"{name}_{suffix}": f"{prefix}{name}_{suffix}"
        for name in traits
        for suffix in METHODS[args.method]["outputs"]
    }


def _state_labels(tree, feature, labels):
    """Preserve numeric-looking strings; never infer state order from frequency."""
    import numbers

    from toytree.data._src.metadata import is_missing_scalar

    metadata = tree.feature_metadata.get(feature, {})
    declared = metadata.get("state_labels")
    if declared is None:
        declared = [
            getattr(n, feature)
            for n in tree
            if hasattr(n, feature) and not is_missing_scalar(getattr(n, feature))
        ]
    integer = bool(len(declared)) and all(
        isinstance(i, numbers.Integral) and not isinstance(i, bool) for i in declared
    )
    return [int(i) for i in labels] if integer else list(labels)


def _infer(tree, args):
    """Call exactly one public reconstruction API without inplace mutation."""
    fields = METHODS[args.method]["fields"]
    kwargs = {key: getattr(args, key) for key in fields}
    traits = kwargs.pop("features", None)
    trait = kwargs.pop("feature", None)
    if trait is not None:
        traits = [trait]
        kwargs["trait" if args.method == "pic" else "data"] = trait
    elif traits is not None:
        kwargs["data"] = traits
    for feature in list(traits or []) + [
        kwargs[key] for key in ("regime", "y_stderr") if kwargs.get(key) is not None
    ]:
        if feature not in tree.features:
            raise ValueError(
                f"Feature {feature!r} is not present; import observations with "
                "load-data first"
            )
    if traits:
        _check_features(tree, _mapping(args, traits), args.overwrite_features)
    elif args.method == "pgls":
        from toytree.pcm.src.regression.pgls import _prepare_pgls_inputs

        _, response, _, _ = _prepare_pgls_inputs(
            tree, args.formula, None, args.y_stderr, args.epsilon
        )
        _check_features(
            tree, _mapping(args, [response.columns[0]]), args.overwrite_features
        )
    if kwargs.get("state_labels") is not None:
        kwargs["state_labels"] = _state_labels(tree, trait, kwargs["state_labels"])
    if args.method == "conjunctive" and kwargs.get("unlabeled_state") is not None:
        from numbers import Integral, Real

        from toytree.data._src.metadata import is_missing_scalar

        labels = kwargs.get("state_labels") or tree.feature_metadata.get(trait, {}).get(
            "state_labels"
        )
        if labels is None:
            labels = [getattr(node, trait, None) for node in tree[: tree.ntips]]
            labels = [value for value in labels if not is_missing_scalar(value)]
        if labels and all(
            isinstance(value, Integral)
            or (isinstance(value, Real) and float(value).is_integer())
            for value in labels
        ):
            try:
                kwargs["unlabeled_state"] = int(kwargs["unlabeled_state"])
            except ValueError as exc:
                raise ValueError(
                    "--unlabeled-state requires an integer for integer states"
                ) from exc
    if kwargs.get("root_prior") is not None:
        prior = kwargs["root_prior"]
        if prior == ["stationary"] and args.method != "ctmc":
            kwargs["root_prior"] = "stationary"
        else:
            try:
                kwargs["root_prior"] = [float(i) for i in prior]
            except ValueError as exc:
                raise ValueError(
                    (
                        "--root-prior requires probabilities; stationary is supported "
                        "only by hidden/correlated CTMC"
                    )
                ) from exc
    # The API expects ordinary paths and positional tuples for bounds.
    for key, value in list(kwargs.items()):
        if isinstance(value, Path):
            kwargs[key] = str(value)
        if key.startswith("bounds_") and value is not None:
            kwargs[key] = tuple(value)
    result = getattr(tree.pcm, METHODS[args.method]["api"])(**kwargs)
    if args.method == "pic":
        result = dict(data=result.to_frame())
    if args.method == "pgls":
        response = result["model_fit"].response_name
        mapping = {"mean": f"{response}_anc", "variance": f"{response}_anc_var"}
        if args.prefix is not None:
            mapping = {key: f"{args.prefix}_{value}" for key, value in mapping.items()}
    else:
        mapping = _mapping(args, traits)
    _check_features(tree, mapping, args.overwrite_features)
    frame = result["data"]
    if set(frame.index) != set(range(tree.nnodes)) or not frame.index.is_unique:
        raise ValueError("Reconstruction must provide exactly one row per node index")
    metadata = {
        key: deepcopy(value)
        for key, value in frame.attrs.get("feature_metadata", {}).items()
    }
    if args.method == "correlated-ctmc":
        for name, labels in result["model_fit"].state_labels.items():
            metadata[f"{name}_anc"] = dict(state_labels=labels, type="categorical")
            metadata[f"{name}_anc_posterior"] = dict(
                state_labels=labels, type="probabilities"
            )
    from ._anc_state_results import validate_result

    validate_result(tree, args.method, result, mapping, metadata)
    work = tree.copy()
    for source, target in mapping.items():
        meta = metadata.setdefault(source, {})
        meta["association"] = "node"
        # Explicit metadata replaces old interpretation when overwriting.
        work.set_node_data(target, frame[source].to_dict(), metadata=meta, inplace=True)
    from toytree.mod._src._validation import commit_tree

    commit_tree(tree, work)
    return result, mapping, metadata, kwargs


def _publish(output, results, payload, bundle):
    """Stage all bytes before replacing destinations; roll back bundle on error."""
    from ._publication import publish, staged_file

    stages = ExitStack()
    bundle_published = False
    was_empty_dir = bool(results and results.exists())
    results_mode = results.stat().st_mode & 0o777 if was_empty_dir else None
    created_parents = []
    try:
        for dest in (output, results):
            if dest is not None:
                missing = []
                parent = dest.parent
                while not parent.exists():
                    missing.append(parent)
                    parent = parent.parent
                for parent in reversed(missing):
                    parent.mkdir()
                    created_parents.append(parent)
        if output:
            commit_output = stages.enter_context(staged_file(payload, output))
        if results:
            with tempfile.TemporaryDirectory(
                dir=results.parent, prefix=".anc-results-"
            ) as tmp:
                staged = Path(tmp) / "bundle"
                staged.mkdir()
                if results_mode is not None:
                    staged.chmod(results_mode)
                for name, data in bundle.items():
                    (staged / name).write_bytes(data)
                # Recheck immediately before publication, including concurrent edits.
                if results.exists():
                    if not results.is_dir() or any(results.iterdir()):
                        raise ValueError("--results-dir is no longer empty")
                    results.rmdir()
                os.replace(staged, results)
                bundle_published = True
        if output:
            commit_output()
    except BaseException:
        if bundle_published:
            shutil.rmtree(results)
        if was_empty_dir and results is not None and not results.exists():
            results.mkdir()
            results.chmod(results_mode)
        raise
    finally:
        stages.close()
        for parent in reversed(created_parents):
            try:
                parent.rmdir()  # remove only still-empty staging parents
            except OSError:
                pass
    if output is None:
        publish(payload.decode("utf-8"), None)


def run_anc_state(args):
    """Infer states, preserve interpretation, and publish requested outputs."""
    from toytree import __version__
    from toytree.cli._tree_transport import (
        read_tree_auto,
        resolve_input_arg,
    )
    from toytree.io.src.trees.writer import write as write_newick

    from ._anc_state_results import (
        encode_value,
        resolved_settings,
        result_tables,
        scientific_fit,
    )
    from ._anc_state_validation import validate_options

    validate_options(args)
    output, results = _destinations(args)
    tree = read_tree_auto(
        resolve_input_arg(args.input), internal_labels=args.internal_labels
    )
    result, feature_map, metadata, settings = _infer(tree, args)
    fit = (
        scientific_fit(args.method, result.get("model_fit"))
        if results or args.stats
        else None
    )
    # Serialize completely before publishing any tree or result files.
    newick = (
        write_newick(
            tree,
            None,
            features=set(tree.features) - {"idx", "height"},
            include_metadata=True,
        )
        + "\n"
    ).encode("utf-8")
    payload = newick
    bundle = {}
    if results:
        bundle = result_tables(tree, result, fit, feature_map, metadata)
        bundle["tree.nwk"] = newick
        record = dict(
            kind="toytree.anc-state.results",
            schema_version=1,
            toytree_version=__version__,
            method=args.method,
            api=METHODS[args.method]["api"],
            settings=encode_value(settings),
            resolved_settings=encode_value(
                resolved_settings(settings, result.get("model_fit"))
            ),
            output_features=feature_map,
            feature_metadata=encode_value(metadata),
            results=encode_value(
                {key: value for key, value in result.items() if key != "model_fit"}
            ),
            model_fit=encode_value(fit),
            files=sorted([*bundle, "results.json"]),
        )
        bundle["results.json"] = (
            json.dumps(record, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
        ).encode("utf-8")
    _publish(output, results, payload, bundle)
    if args.stats:
        summary = [
            f"anc-state {args.method}: {tree.nnodes} nodes; "
            f"{len(feature_map)} output features"
        ]
        for key in (
            "model",
            "nobs",
            "log_likelihood",
            "converged",
            "complete",
            "stopping_reason",
            "optimizer_message",
            "sampler_message",
        ):
            if fit is not None and key in fit:
                summary.append(f"  {key}: {fit[key]}")
        print("\n".join(summary), file=sys.stderr)
