"""Bounded improvement-driven continuation and perturbation allocation."""

import warnings

import numpy as np
import pandas as pd

from toytree.infer.src.search._sequence_perturbation import _sample_nni_neighbor
from toytree.infer.src.search._sequence_resume import SearchSession
from toytree.utils import ToytreeError


def _adaptive_search(
    tree,
    alignment,
    *,
    max_evaluations,
    max_refits,
    n_perturbations=2,
    perturbation_steps=3,
    seed=None,
    max_evaluations_per_attempt=None,
    max_refits_per_attempt=None,
    improvement_tol=1e-6,
    **options,
):
    """Run prevalidated searches with retained state across allowance boundaries.

    Each new start receives the initial caps. An incomplete, globally improving
    chunk gets doubled caps on continuation. Pending scans/audits continue even
    without a committed improvement. At the global proposal limit, sampled
    improving candidates can use remaining fits without completing the scan.
    A completed, failed, or noncompetitive round releases work to the next
    perturbation. Caps never exceed remaining totals. Continuations keep the
    same start ID and do not draw random numbers.
    """
    rng = np.random.default_rng(seed)
    pbase = (
        max_evaluations_per_attempt
        if max_evaluations_per_attempt is not None
        else max(1, max_evaluations // (n_perturbations + 1))
    )
    fbase = (
        max_refits_per_attempt
        if max_refits_per_attempt is not None
        else max(1, max_refits // (n_perturbations + 1))
    )
    # Python integers keep doubled allowances safe for NumPy integer inputs.
    pbase, fbase = int(pbase), int(fbase)
    pcap, fcap = pbase, fbase
    candidate = tree
    best = None
    rows, results, notes = [], [], []
    seen = set()
    proposals = refits = moves = start_id = 0
    session = None
    max_rounds = options.pop("max_rounds", 10)
    kind, walk = "initial", ()
    best_attempt = 0
    stop = "attempts_finished"
    while True:
        if rows and (proposals >= max_evaluations or refits >= max_refits):
            stop = "max_evaluations" if proposals >= max_evaluations else "max_refits"
            break
        plimit = min(pcap, max_evaluations - proposals)
        flimit = min(fcap, max_refits - refits)
        topology = candidate.get_topology_id()
        row = dict(
            attempt=len(rows),
            start=start_id,
            kind=kind,
            initial_topology=topology,
            duplicate=topology in seen,
            walk=walk,
            proposal_limit=plimit,
            refit_limit=flimit,
            proposals=0,
            full_refits=1 if session is None else 0,
            accepted=False,
            search_complete=False,
            log_likelihood=np.nan,
            stop_reason="initial_fit_failed",
            error="",
            budget_scope=None,
        )
        seen.add(topology)
        result = None
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                if session is None:
                    session = SearchSession(
                        candidate,
                        alignment,
                        improvement_tol=improvement_tol,
                        **options,
                    )
                result = session.advance(
                    max_evaluations=plimit,
                    max_refits=flimit,
                    max_rounds=max_rounds,
                    finalize_proposals=plimit == max_evaluations - proposals,
                    final_refits=max_refits - refits - flimit,
                )
            except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                if best is None:
                    raise
                row["error"] = str(exc)
        # Finalization can spend the global refit reserve beyond this chunk's
        # normal allowance, without requesting any more local proposals.
        if result is not None and result["full_refits"] > flimit:
            flimit = max_refits - refits
            row["refit_limit"] = flimit
        notes.extend(f"chunk {len(rows)}: {w.message}" for w in caught)
        if result is not None:
            notes.extend(
                f"chunk {len(rows)}: {note}" for note in result.get("warnings", [])
            )
            for key in (
                "proposals",
                "full_refits",
                "search_complete",
                "log_likelihood",
                "stop_reason",
            ):
                row[key] = result[key]
            row["error"] = "; ".join(result["errors"])
            if best is None or result["log_likelihood"] > (
                best["log_likelihood"] + improvement_tol
            ):
                best, best_attempt = result, len(rows)
                row["accepted"] = True
            elif (
                kind == "continuation"
                and result["search_complete"]
                and result["log_likelihood"] == best["log_likelihood"]
                and result["tree"].get_topology_id() == best["tree"].get_topology_id()
            ):
                best, best_attempt = result, len(rows)
        if row["error"]:
            notes.append(f"chunk {len(rows)}: {row['error']}")
        if row["stop_reason"] == "max_evaluations":
            row["budget_scope"] = (
                "attempt" if plimit < max_evaluations - proposals else "total"
            )
        elif row["stop_reason"] == "max_refits":
            row["budget_scope"] = "attempt" if flimit < max_refits - refits else "total"
        proposals += row["proposals"]
        refits += row["full_refits"]
        row["best_log_likelihood"] = best["log_likelihood"]
        # Finish pending decisions before judging a round's topology progress.
        continue_run = (
            result is not None
            and (session.pending or (row["accepted"] and result["accepted_moves"] > 0))
            and row["stop_reason"] in ("max_evaluations", "max_refits", "max_rounds")
        )
        row["pending_work"] = bool(result is not None and session.pending)
        row["continue_eligible"] = continue_run
        rows.append(row)
        results.append(result)
        if proposals >= max_evaluations or refits >= max_refits:
            stop = "max_evaluations" if proposals >= max_evaluations else "max_refits"
            break
        if continue_run:
            candidate = result["tree"]
            kind, walk = "continuation", ()
            pcap, fcap = 2 * pcap, 2 * fcap
        else:
            if session is not None:
                session.close()
                session = None
            if start_id == n_perturbations:
                break
            start_id += 1
            candidate = best["tree"].copy()
            walk = []
            for _ in range(perturbation_steps):
                candidate = _sample_nni_neighbor(candidate, rng)
                walk.append(candidate.get_topology_id())
                moves += 1
            kind, walk = "perturbation", tuple(walk)
            pcap, fcap = pbase, fbase
    if session is not None:
        session.close()
    table = pd.DataFrame(rows).set_index("attempt")
    endpoints = table.groupby("start", sort=False).tail(1)
    complete = len(endpoints) == n_perturbations + 1 and bool(
        endpoints.search_complete.all()
    )
    if complete:
        stop = "attempts_finished"
    return dict(
        tree=best["tree"],
        log_likelihood=best["log_likelihood"],
        best_result=best,
        best_attempt=best_attempt,
        attempts=table,
        results=tuple(results),
        proposals=proposals,
        full_refits=refits,
        perturbation_moves=moves,
        stop_reason=stop,
        complete=complete,
        warnings=notes,
    )
