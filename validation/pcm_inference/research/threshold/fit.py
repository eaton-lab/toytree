"""Archived experimental dispatcher using the shared result and summary contract."""

import numpy as np
import pandas as pd

from toytree.pcm.src.traits._threshold_diagnostics import diagnostic_chunk_size
from toytree.pcm.src.traits.fit_discrete_threshold_mcmc import (
    PCMDiscreteThresholdMCMCFitResult,
    _summarize,
    _summarize_block,
)
from validation.pcm_inference.research.threshold._threshold_sampler import sample_chains


def _fit(model, nchains, nsteps, burnin, thin, seed, **execution):
    """Run chains and summarize all sampled coordinates and cumulative cuts."""
    sampled = sample_chains(
        model,
        nchains=nchains,
        nsteps=nsteps,
        burnin=burnin,
        thin=thin,
        seed=seed,
        **execution,
    )
    records = pd.DataFrame(sampled.pop("chain_diagnostics"))
    complete = bool(
        records["error"].isna().all() and (records["completed_sweeps"] == nsteps).all()
    )
    liabilities = sampled["group_liability_draws"]
    cuts = sampled["threshold_draws"]
    summary = {}
    chunk = diagnostic_chunk_size(*liabilities.shape[:2])
    for start in range(0, model.ngroups, chunk):
        groups = range(start, min(model.ngroups, start + chunk))
        fixed = [g == model.root and model.root_fixed is not None for g in groups]
        records_block = _summarize_block(
            liabilities[:, :, start : start + chunk], fixed, complete
        )
        for group, record in zip(groups, records_block):
            name = "root_liability" if group == model.root else f"liability[{group}]"
            summary[name] = record
        from validation.pcm_inference.research.threshold._threshold_execution import (
            _release_pages,
        )

        _release_pages(liabilities)
    for index in range(model.nstates - 1):
        summary[f"threshold[{index}]"] = _summarize(
            cuts[:, :, index], index == 0 or not model.free_thresholds, complete
        )
    if model.free_thresholds:
        logs = np.log(np.diff(cuts, axis=2))
        for index in range(model.nstates - 2):
            summary[f"log_gap[{index}]"] = _summarize(
                logs[:, :, index], False, complete
            )
    summary = pd.DataFrame.from_dict(summary, orient="index")
    summary.index.name = "quantity"
    converged = complete and bool(summary.status.isin(["fixed", "passed"]).all())
    message = (
        "All chains completed and sampling checks passed."
        if converged
        else "All chains completed; inspect R-hat and effective sample sizes."
        if complete
        else "One or more chains failed; inspect chain_diagnostics."
    )
    return PCMDiscreteThresholdMCMCFitResult(
        state_labels=model.labels,
        trait_name=model.name,
        nobs=model.nobs,
        nobserved_groups=model.nobserved_groups,
        root_state=model.root_fixed,
        thresholds_input=None
        if model.free_thresholds
        else tuple(model.fixed_thresholds),
        priors=model.priors.copy(),
        node_groups=model.node_groups.copy(),
        root_group=model.root,
        sampler_settings=dict(
            nchains=int(nchains),
            nsteps=int(nsteps),
            burnin=int(burnin),
            thin=int(thin),
            njobs=execution.get("njobs", 1),
            checkpoint_interval=execution.get("checkpoint_interval", 1000),
            sampler=execution.get("sampler", "gibbs"),
        ),
        chain_diagnostics=records,
        summary=summary,
        complete=complete,
        converged=converged,
        sampler_message=message,
        data_fingerprint=model.fingerprint,
        **sampled,
    )
