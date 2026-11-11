"""Lossless ancestral reconstruction records and human-readable tables.

The outer result document is ordinary JSON. Scientific values use explicit
container records and the Newick v2 scalar codec, never pickle or executable code.
"""

import json
from collections.abc import Mapping

import numpy as np
import pandas as pd

from toytree.io.src.trees._values import pack, unpack

# Explicit scientific field allowlists. Private inference caches, and especially
# threshold draws/memmaps, must never be traversed by a generic dataclass export.
FIT_COMMON = (
    "model log_likelihood nparams nobs converged optimizer_message "
    "optimizer_nit optimizer_nfev boundary optimizer_starts"
).split()
FIT_FIELDS = {
    "ctmc": "nstates state_labels state_frequencies root_prior qmatrix fixed_rates",
    "hidden-ctmc": (
        "nstates nhidden rate_model hidden_model state_labels "
        "hidden_labels compound_states qmatrix root_prior "
        "root_prior_specification fixed_rates bounds_rates"
    ),
    "correlated-ctmc": (
        "trait_names state_labels compound_states qmatrix "
        "parameter_table root_prior root_prior_specification "
        "fixed_rates bounds_rates nobserved_by_trait"
    ),
    "continuous": "mu sigma2 alpha r",
    "continuous-regime": (
        "process_model regime_labels shared parameter_table root_state "
        "root_state_input root_regime bounds_alpha mean_design_rank "
        "mean_design_condition"
    ),
    "multivariate-continuous": (
        "process_model trait_names R A correlation root_states "
        "optimum_states root_states_input selection bounds_alpha "
        "diffusion_rank mean_design_rank mean_design_condition"
    ),
    "pgls": (
        "params bse vcov fittedvalues resid sigma2 lambda_ "
        "lambda_optimized lambda_bounds response_name design_columns "
        "sigma2_ml df_resid uncertainty retained_tips dropped_tips "
        "normalization_height observation_variances diagnostics"
    ),
    "threshold": (
        "state_labels trait_name nobserved_groups root_state "
        "thresholds_input priors node_groups root_group sample_steps "
        "chain_seeds sampler_settings chain_diagnostics summary "
        "complete sampler_message data_fingerprint storage_path "
        "execution_provenance run_history stopping_reason "
        "probability_diagnostics root_model regime_labels regime_codes "
        "regime_supplied alpha_input optimum_input time_scale "
        "identifiability prior_version"
    ),
}


def encode_value(value):
    """Encode labels, MultiIndexes, arrays and nested values without coercion."""
    if isinstance(value, pd.DataFrame):
        return dict(
            type="dataframe",
            index=encode_value(value.index),
            columns=encode_value(value.columns),
            data=encode_value(value.to_numpy(dtype=object).tolist()),
            dtypes=[str(i) for i in value.dtypes],
            attrs=encode_value(value.attrs),
        )
    if isinstance(value, pd.Series):
        return dict(
            type="series",
            index=encode_value(value.index),
            name=encode_value(value.name),
            data=encode_value(value.tolist()),
            dtype=str(value.dtype),
            attrs=encode_value(value.attrs),
        )
    if isinstance(value, pd.Index):
        return dict(
            type="multiindex" if isinstance(value, pd.MultiIndex) else "index",
            names=encode_value(list(value.names)),
            data=encode_value(value.tolist()),
        )
    if isinstance(value, np.ndarray):
        return dict(
            type="array",
            shape=list(value.shape),
            dtype=str(value.dtype),
            data=encode_value(value.tolist()),
        )
    if isinstance(value, Mapping):
        return dict(
            type="mapping",
            items=[[encode_value(k), encode_value(v)] for k, v in value.items()],
        )
    if isinstance(value, (tuple, list)):
        return dict(
            type="tuple" if isinstance(value, tuple) else "list",
            items=[encode_value(i) for i in value],
        )
    return dict(type="scalar", value=pack(value))


def decode_value(record):
    """Restore scientific result records for readers and round-trip tests."""
    kind = record["type"]
    if kind == "scalar":
        return unpack(record["value"])
    if kind == "mapping":
        return {decode_value(k): decode_value(v) for k, v in record["items"]}
    if kind in {"list", "tuple"}:
        values = [decode_value(i) for i in record["items"]]
        return tuple(values) if kind == "tuple" else values
    if kind in {"index", "multiindex"}:
        values, names = decode_value(record["data"]), decode_value(record["names"])
        return (
            pd.MultiIndex.from_tuples(values, names=names)
            if kind == "multiindex"
            else pd.Index(values, name=names[0], tupleize_cols=False)
        )
    if kind == "array":
        # Never allow object reconstruction or arbitrary dtype objects.
        dtype = np.dtype(record["dtype"])
        if dtype.kind not in "biufUSO":
            raise ValueError("Unsupported result array dtype")
        return np.asarray(decode_value(record["data"]), dtype=dtype).reshape(
            record["shape"]
        )
    if kind in {"dataframe", "series"}:
        kwargs = dict(
            data=decode_value(record["data"]), index=decode_value(record["index"])
        )
        if kind == "dataframe":
            obj = pd.DataFrame(
                **kwargs, columns=decode_value(record["columns"]), dtype=object
            )
            for col, dtype in zip(obj.columns, record["dtypes"]):
                if dtype != "object":
                    obj[col] = obj[col].astype(dtype)
        else:
            obj = pd.Series(
                **kwargs, name=decode_value(record["name"]), dtype=record["dtype"]
            )
        obj.attrs = decode_value(record["attrs"])
        return obj
    raise ValueError(f"Unsupported result record type: {kind}")


def scientific_fit(method, fit):
    """Select public scientific fields without serializing a live model."""
    if fit is None:
        return None
    fields = FIT_COMMON + FIT_FIELDS[method].split()
    result = {name: getattr(fit, name) for name in fields if hasattr(fit, name)}
    if method in {
        "ctmc",
        "hidden-ctmc",
        "correlated-ctmc",
        "continuous",
        "continuous-regime",
        "multivariate-continuous",
    }:
        from toytree.pcm.src._shared.aic_table import aic_table

        result["information_criteria"] = aic_table([fit])
    return result


def _cell(value):
    if isinstance(value, (tuple, list, dict, np.ndarray)):
        return json.dumps(
            encode_value(value),
            ensure_ascii=False,
            allow_nan=False,
            separators=(",", ":"),
        )
    return value


def tsv(frame, *, index=True):
    """Quote delimiters and encode structured cells; JSON is the typed authority."""
    frame = frame.copy()
    for column in frame:
        frame[column] = frame[column].map(_cell)
    return frame.to_csv(sep="\t", index=index, na_rep="NA").encode("utf-8")


def result_tables(tree, result, fit_values, feature_map, metadata):
    """Build readable views with explicit identifiers for compound results."""
    nodes = result["data"].copy()
    nodes.index.name = "idx"
    if "name" not in nodes:
        nodes.insert(0, "name", [tree[int(i)].name for i in nodes.index])
    tables = {"nodes.tsv": tsv(nodes)}
    rows = []
    for source, target in feature_map.items():
        meta = metadata.get(source, {})
        labels = (
            meta.get("state_labels")
            if meta.get("type") == "probabilities"
            else meta.get("notes", {}).get("component_labels")
        )
        if labels is None:
            continue
        for idx, values in result["data"][source].items():
            for label, value in zip(labels, values):
                rows.append(
                    dict(
                        idx=idx,
                        feature=target,
                        state=label,
                        value=value,
                        quantity="mcse" if source.endswith("_mcse") else "probability",
                    )
                )
    if rows:
        tables["probabilities.tsv"] = tsv(pd.DataFrame(rows), index=False)
    if "joint_posterior" in result:
        joint = result["joint_posterior"]
        rows = [
            dict(
                idx=idx,
                trait_1=joint.columns.names[0],
                state_1=states[0],
                trait_2=joint.columns.names[1],
                state_2=states[1],
                probability=value,
            )
            for idx, row in joint.iterrows()
            for states, value in row.items()
        ]
        tables["joint-posterior.tsv"] = tsv(pd.DataFrame(rows), index=False)
    if "node_covariance" in result:
        rows = [
            dict(idx=idx, trait_1=a, trait_2=b, covariance=matrix.loc[a, b])
            for idx, matrix in result["node_covariance"].items()
            for a in matrix.index
            for b in matrix.columns
        ]
        tables["node-covariance.tsv"] = tsv(pd.DataFrame(rows), index=False)
    if "probability_diagnostics" in result:
        tables["probability-diagnostics.tsv"] = tsv(result["probability_diagnostics"])
    for name, value in (fit_values or {}).items():
        filename = {
            "parameter_table": "parameters",
            "params": "coefficients",
            "summary": "summary",
        }.get(name, name.replace("_", "-")) + ".tsv"
        if isinstance(value, pd.DataFrame):
            if name in {"vcov", "R", "A", "correlation"}:
                rows = [
                    dict(row_label=a, column_label=b, value=value.loc[a, b])
                    for a in value.index
                    for b in value.columns
                ]
                tables[filename] = tsv(pd.DataFrame(rows), index=False)
            else:
                tables[filename] = tsv(value)
        elif isinstance(value, pd.Series):
            tables[filename] = tsv(value.to_frame(name="value"))
    scalars = {
        key: value
        for key, value in (fit_values or {}).items()
        if value is None or isinstance(value, (str, bool, int, float, np.number))
    }
    if scalars:
        tables["fit-summary.tsv"] = tsv(
            pd.DataFrame(list(scalars.items()), columns=["field", "value"]), index=False
        )
    if "parameters.tsv" not in tables:
        params = {
            key: scalars[key]
            for key in ("mu", "sigma2", "alpha", "r", "root_state", "lambda_")
            if key in scalars
        }
        if params:
            tables["parameters.tsv"] = tsv(
                pd.DataFrame(list(params.items()), columns=["parameter", "value"]),
                index=False,
            )
    # Hidden/correlated Q arrays have compound state labels outside the array.
    q = (fit_values or {}).get("qmatrix")
    if isinstance(q, np.ndarray):
        labels = fit_values["compound_states"]
        rows = [
            dict(from_state=a, to_state=b, rate=q[i, j])
            for i, a in enumerate(labels)
            for j, b in enumerate(labels)
        ]
        tables["qmatrix.tsv"] = tsv(pd.DataFrame(rows), index=False)
    return tables


def validate_result(tree, method, result, mapping, metadata):
    """Check public reconstruction contracts before installing any features.

    Optimizer convergence and MCMC precision remain scientific diagnostics;
    finite usable estimates are not rejected solely for a convergence warning.
    """
    from numbers import Integral

    from toytree.data._src.metadata import validate_feature_values

    frame = result["data"]
    if (
        not frame.index.is_unique
        or not frame.columns.is_unique
        or any(
            isinstance(i, (bool, np.bool_)) or not isinstance(i, Integral)
            for i in frame.index
        )
        or set(frame.index) != set(range(tree.nnodes))
    ):
        raise ValueError("Reconstruction must provide exactly one row per node index")
    if not set(mapping).issubset(frame.columns):
        raise ValueError("Reconstruction is missing generated feature columns")
    fit = result.get("model_fit")
    if method == "threshold" and not fit.complete:
        raise ValueError(
            "Threshold chains are incomplete; no reconstructed tree can be published"
        )
    if (
        fit is not None
        and hasattr(fit, "log_likelihood")
        and not np.isfinite(fit.log_likelihood)
    ):
        raise ValueError("Reconstruction fit has a nonfinite log likelihood")
    continuous = method in {
        "continuous",
        "continuous-regime",
        "multivariate-continuous",
        "pic",
        "pgls",
    }
    for source in mapping:
        values = frame[source].tolist()
        meta = metadata.setdefault(source, {})
        if meta.get("type") == "probabilities":
            array = np.asarray(values, dtype=float)
            if (
                array.shape != (tree.nnodes, len(meta["state_labels"]))
                or not np.isfinite(array).all()
            ):
                raise ValueError(
                    (
                        "Posterior probabilities must be finite and match node/state "
                        "dimensions"
                    )
                )
        validate_feature_values(values, meta)
        notes = meta.setdefault("notes", {})
        if continuous or source.endswith(
            ("_liability_mean", "_liability_lower", "_liability_upper")
        ):
            array = np.asarray(values, dtype=float)
            if array.shape != (tree.nnodes,) or not np.isfinite(array).all():
                raise ValueError(
                    f"Reconstruction {source!r} must contain finite node values"
                )
            if source.endswith("_anc_var") or source == "variance":
                if (array < 0).any():
                    raise ValueError(f"Reconstruction {source!r} has negative variance")
                notes.update(
                    quantity="conditional variance",
                    conditions="fitted model parameters",
                )
            elif "_liability_" in source:
                notes.update(
                    quantity=source.rsplit("_", 1)[-1],
                    uncertainty="posterior liability; 95% equal-tail interval",
                )
        if source.endswith("_mcse"):
            array = np.asarray(values, dtype=float)
            size = len(meta.get("notes", {}).get("component_labels", ()))
            if (
                array.shape != (tree.nnodes, size)
                or np.isinf(array).any()
                or (array < 0).any()
            ):
                raise ValueError(
                    (
                        "Probability MCSE must match state order and be nonnegative or "
                        "unavailable"
                    )
                )
            notes["quantity"] = "Monte Carlo standard error of posterior probability"
        if not notes:
            meta.pop("notes")
    if method == "threshold":
        prefix = next(iter(mapping)).removesuffix("_anc")
        if (
            frame[f"{prefix}_liability_lower"] > frame[f"{prefix}_liability_upper"]
        ).any():
            raise ValueError("Liability credible interval endpoints are reversed")
    if "joint_posterior" in result:
        joint = result["joint_posterior"]
        if not joint.index.equals(frame.index) or not joint.columns.is_unique:
            raise ValueError("Joint posterior node/state alignment is invalid")
        for row in joint.to_numpy():
            validate_feature_values(
                [tuple(row)],
                {"type": "probabilities", "state_labels": list(range(len(row)))},
            )
    if "node_covariance" in result:
        from toytree.pcm.src.continuous._multivariate_gaussian import (
            positive_semidefinite,
        )

        covariances = result["node_covariance"]
        traits = list(fit.trait_names)
        if set(covariances) != set(frame.index):
            raise ValueError("Node covariance rows do not match reconstruction nodes")
        for idx, covariance in covariances.items():
            if list(covariance.index) != traits or list(covariance.columns) != traits:
                raise ValueError("Node covariance trait order is invalid")
            positive_semidefinite(covariance, len(traits), "node covariance")
            expected = [frame.loc[idx, f"{name}_anc_var"] for name in traits]
            if not np.allclose(np.diag(covariance), expected, rtol=1e-12, atol=0):
                raise ValueError(
                    "Node covariance diagonal disagrees with reconstructed variances"
                )


def resolved_settings(settings, fit):
    """Overlay effective public fit settings without traversing model caches.

    The requested API arguments remain separately recorded. Conditional defaults
    and adaptive run lengths are taken from the resulting fit when available.
    """
    resolved = dict(settings)
    if fit is None:
        return resolved
    for key in (
        "state_labels",
        "nstates",
        "nhidden",
        "root_prior",
        "root_model",
        "shared",
        "selection",
        "bounds_alpha",
        "bounds_rates",
        "root_state",
        "priors",
        "storage_path",
        "regime_labels",
        "compound_states",
    ):
        if hasattr(fit, key):
            resolved[key] = getattr(fit, key)
    for source, target in (
        ("hidden_labels", "hidden_names"),
        ("root_states_input", "root_states"),
        ("alpha_input", "alpha"),
        ("optimum_input", "optimum"),
    ):
        if hasattr(fit, source):
            resolved[target] = getattr(fit, source)
    if hasattr(fit, "sampler_settings"):
        resolved.update(fit.sampler_settings)
    return resolved
