"""One complete-search measurement; parent enforces a per-repetition timeout."""

import json
import os
import resource
import sys
import time
import warnings
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration

os.sched_setaffinity(0, {2})
index, mode, output = int(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
case = json.loads(
    Path(
        os.environ.get(
            "TOYTREE_PARITY_MANIFEST", "validation/fast_search/inputs/manifest.json"
        )
    ).read_text()
)[index]
model = toytree.infer.NucleotideModel(
    case["model"], **case.get("starting_parameters", case["generating_parameters"])
)
mixture = (
    toytree.infer.SiteRateMixture.discrete_gamma(case["alpha"])
    if case["alpha"]
    else None
)
alignment = toytree.io.read_alignment(case["fasta"])
start = toytree.tree(case["start"])
options = dict(
    model=model,
    rate_mixture=mixture,
    fit_parameters=("kappa", "base_frequencies")
    if case["model"] == "HKY85"
    else ("exchangeabilities", "base_frequencies"),
    fit_alpha=bool(case["alpha"]),
    max_evaluations=100000,
    max_refits=1000,
    max_rounds=30,
    max_cycles=10,
    full=True,
)
config = SearchConfig(
    pruning_backend="numba",
    nni_backend="numba",
    branch_backend="coordinate",
    nni_strategy="screen",
    nni_batching="compatible",
    joint_starts="first_verified",
)
# Warm a small case to compile/load kernels before the measured search.
warm = toytree.rtree.unittree(6, seed=21).unroot()
for node in warm[:-1]:
    node._dist *= 0.1
warmdata = warm.pcm.simulate_sequence_alignment(
    200, model=model, rate_mixture=mixture, seed=29
)
cold = time.perf_counter()
with search_configuration(config), warnings.catch_warnings():
    warnings.simplefilter("ignore")
    try:
        toytree.infer.search_sequence_tree_joint(
            warm, warmdata, **{**options, "max_cycles": 1}, search_mode=mode
        )
    except Exception:
        pass  # A small warm-up failure is not an inference result.
cold = time.perf_counter() - cold
print("READY", flush=True)
record = dict(dataset=case["dataset"], mode=mode, cold_warmup_seconds=cold)
with search_configuration(config), warnings.catch_warnings(record=True) as caught:
    begin = time.perf_counter()
    try:
        result = toytree.infer.search_sequence_tree_joint(
            start, alignment, **options, search_mode=mode
        )
        elapsed = time.perf_counter() - begin
        model = result["fitted_model"]
        fitted_mixture = result["rate_mixture"]
        with search_configuration(SearchConfig()):
            independent = toytree.infer.sequence_tree_loglikelihood(
                result["tree"], alignment, model=model, rate_mixture=fitted_mixture
            )
        np.testing.assert_allclose(
            independent, result["log_likelihood"], atol=1e-6, rtol=1e-10
        )
        record.update(
            seconds=elapsed,
            score=result["log_likelihood"],
            independent_score=independent,
            complete=result["complete"],
            stop=result["stop_reason"],
            errors=result["errors"],
            proposals=result["proposals"],
            full_refits=result["full_refits"],
            tree=result["tree"].write(dist_formatter="%.17g", internal_labels=None),
            frequencies=model.base_frequencies.tolist(),
            exchangeabilities=model.exchangeabilities.tolist(),
            alpha=fitted_mixture.alpha,
            rf=(result["tree"].distance.get_treedist_rf(toytree.tree(case["truth"]))
                if case.get("truth") is not None else None),
        )
    except Exception as exc:
        record.update(seconds=time.perf_counter() - begin, failed=True, error=repr(exc))
    record["warnings"] = [str(item.message) for item in caught]
record["peak_process_mib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
output.write_text(json.dumps(record, indent=2) + "\n")
