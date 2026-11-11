"""Private in-memory continuation of a fixed-model NNI search.

Budget pauses retain the current scan, sorted proposals, and audit incumbent.
No public serialization contract; one session belongs to one fixed input/model.
"""

import copy
import warnings

import numpy as np
import pandas as pd

from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.likelihood.sequence_tree import (
    _SequencePruning,
    _validate_tree_model,
    fit_sequence_tree,
    sequence_tree_loglikelihood,
)
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.mod._src.tree_move import _validate_move_tree
from toytree.utils import ToytreeError

HISTORY_COLUMNS = [
    "round",
    "edge",
    "order",
    "local_log_likelihood",
    "verified_log_likelihood",
    "refitted_log_likelihood",
    "accepted",
    "status",
    "error",
]


class SearchSession:
    """Retain a search generator and advance it by additional work allowances."""

    def __init__(self, tree, alignment, **options):
        self._snapshot = None
        self._driver = _run(self, tree, alignment, **options)
        self._request = next(self._driver)
        self._done = None
        self._totals = dict.fromkeys(
            (
                "proposals",
                "full_refits",
                "rounds",
                "accepted_moves",
                "local_likelihood_evaluations",
                "full_likelihood_checks",
            ),
            0,
        )
        self.pending = False
        self._reported_warnings = set()

    def advance(
        self,
        *,
        max_evaluations,
        max_refits,
        max_rounds=10,
        finalize_proposals=False,
        final_refits=0,
    ):
        """Spend additional allowances and return an owned snapshot.

        At the global proposal limit, ``finalize_proposals`` ends a partial
        scan and releases ``final_refits`` extra fits for its candidates.
        Intermediate chunks leave both options disabled to retain their scan.
        """
        remaining = {
            "proposal": int(max_evaluations),
            "refit": int(max_refits),
            "round": int(max_rounds),
        }
        reasons = {
            "proposal": "max_evaluations",
            "refit": "max_refits",
            "round": "max_rounds",
        }
        while self._done is None:
            if finalize_proposals and not remaining["proposal"]:
                # Release the reserve also when the last proposal completed
                # the scan and the next operation is already a refit.
                remaining["refit"] += int(final_refits)
                final_refits = 0
            finish_scan = (
                finalize_proposals
                and self._request == "proposal"
                and not remaining["proposal"]
            )
            if not finish_scan:
                if not remaining[self._request]:
                    break
                remaining[self._request] -= 1
            try:
                self._request = self._driver.send(True if finish_scan else None)
            except StopIteration as end:
                self._done = end.value
        reason = self._done or reasons[self._request]
        result = self._snapshot(reason)
        fresh = [w for w in result["warnings"] if w not in self._reported_warnings]
        self._reported_warnings.update(result["warnings"])
        result["warnings"] = fresh
        # Public adaptive chunk counts describe newly consumed work only.
        for key in self._totals:
            total = result[key]
            result[key] -= self._totals[key]
            self._totals[key] = total
        self.pending = self._done is None and self._request != "round"
        return result

    def close(self):
        """Release directional caches and retained proposals when a start ends."""
        self._driver.close()
        self._snapshot = None


def _run(
    self,
    tree,
    alignment,
    *,
    model=None,
    rate_mixture=None,
    ambiguity="likelihood",
    max_length=10.0,
    max_iter=500,
    tol=1e-6,
    improvement_tol=1e-6,
    verify_neighbors=False,
):
    """Yield before every charged operation; keep decisions across pauses."""
    model = copy.deepcopy(_validate_tree_model(tree, model))
    _validate_move_tree(tree)
    codes, labels = _alignment(alignment, "fractional", minimum=4)
    prepared = PreparedAlignment(codes, labels)
    context = _SequencePruning(tree, prepared, model, ambiguity, rate_mixture)
    mixture = copy.deepcopy(context.rate_mixture)
    nonempty = context.n_observed > 0
    ninput, nused = context.nsites, int(nonempty.sum())
    if nused == 0:
        raise ToytreeError("Search requires observed sites.")
    prepared = prepared.select_sites(nonempty)
    current = tree.unroot()
    cache = EdgeLikelihoodCache(current, prepared, model, ambiguity, mixture)
    current = cache.materialize()
    options = dict(
        model=model,
        rate_mixture=mixture,
        ambiguity=ambiguity,
        max_length=max_length,
        max_iter=max_iter,
        tol=tol,
        full=True,
    )
    notes, errors, rows = [], [], []

    refits = 0

    def refit(candidate):
        nonlocal refits
        refits += 1
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                return fit_sequence_tree(candidate, prepared, **options)
            finally:
                notes.extend(str(w.message) for w in caught)

    def verify(candidate, expected):
        actual = sequence_tree_loglikelihood(
            candidate, prepared, model=model, rate_mixture=mixture, ambiguity=ambiguity
        )
        if not np.isfinite(actual) or abs(actual - expected) > 1e-6 + 1e-10 * abs(
            actual
        ):
            raise ToytreeError(
                "Cached/refitted likelihood disagrees with complete pruning."
            )
        return actual

    initial = best = None
    attempted = evaluations = checks = accepted = rounds = 0
    stop = None

    def snapshot(reason):
        fit_copies = {}
        for key, fit in (("initial_fit", initial), ("best_fit", best)):
            fit_copies[key] = copy.deepcopy(fit)
            if fit is not None:
                scores = np.zeros(ninput)
                scores[nonempty] = np.asarray(fit["site_log_likelihoods"])
                fit_copies[key]["site_log_likelihoods"] = pd.Series(scores)
        complete = reason in ("no_improving_nni", "no_improving_refitted_nni")
        result = dict(
            tree=fit_copies["best_fit"]["tree"],
            log_likelihood=best["log_likelihood"],
            initial_log_likelihood=initial["log_likelihood"],
            model=copy.deepcopy(model),
            rate_mixture=copy.deepcopy(mixture),
            ambiguity=ambiguity,
            nsites=ninput,
            nsites_used=nused,
            history=pd.DataFrame([r.copy() for r in rows], columns=HISTORY_COLUMNS),
            stop_reason=reason,
            search_complete=complete,
            neighborhood_verified=reason == "no_improving_refitted_nni",
            full_refits=refits,
            rounds=rounds,
            proposals=attempted,
            accepted_moves=accepted,
            local_likelihood_evaluations=evaluations,
            full_likelihood_checks=checks + 1,
            errors=list(errors),
            warnings=list(dict.fromkeys(notes)),
            **fit_copies,
        )
        if not complete:
            result["warnings"].append(
                f"Sequence topology search stopped: {reason}; "
                "returning best verified tree."
            )
        return result

    self._snapshot = snapshot
    yield "refit"
    initial = best = refit(current)
    verify(best["tree"], best["log_likelihood"])
    while True:
        yield "round"
        rounds += 1
        round_id = rounds
        try:
            cache = EdgeLikelihoodCache(
                best["tree"], prepared, model, ambiguity, mixture
            )
        except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
            errors.append(str(exc))
            stop = "numerical_failure"
            break
        proposals = []
        neighbors = []
        round_start = attempted
        failed = False
        truncated = False
        for local in cache.neighborhoods():
            if (yield "proposal"):
                truncated = True
                break
            attempted += 1
            row = dict(
                round=round_id,
                edge=(local.u, local.v),
                order=local.order,
                local_log_likelihood=np.nan,
                verified_log_likelihood=np.nan,
                refitted_log_likelihood=np.nan,
                accepted=False,
                status="evaluated",
                error="",
            )
            rows.append(row)
            try:
                lengths, score = local.fit(max_length, max_iter, tol)
                neighbors.append((score, local, lengths, row))
                row["local_log_likelihood"] = score
                if score > best["log_likelihood"] + improvement_tol:
                    proposals.append((score, local, lengths, row))
            except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                row.update(status="failed", error=str(exc))
                errors.append(str(exc))
                failed = True
            evaluations += local.evaluations
            if failed:
                break
        if failed:
            stop = "numerical_failure"
            break
        improved = False
        for score, local, lengths, row in sorted(proposals, key=lambda x: -x[0]):
            yield "refit"
            try:
                candidate = cache.materialize(local, lengths)
                checks += 1
                row["verified_log_likelihood"] = verify(candidate, score)
                fit = refit(candidate)
                checks += 1
                exact = verify(fit["tree"], fit["log_likelihood"])
                row["refitted_log_likelihood"] = exact
                if exact < score - 1e-6:
                    raise ToytreeError(
                        "Full refit reduced the verified candidate likelihood."
                    )
                if exact > best["log_likelihood"] + improvement_tol:
                    best = fit
                    row.update(accepted=True, status="accepted")
                    accepted += 1
                    improved = True
                    break
            except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                row.update(status="failed", error=str(exc))
                errors.append(str(exc))
                failed = True
                break
        if failed:
            stop = "numerical_failure"
            break
        if truncated:
            # A verified improvement from a partial scan is useful, but is not
            # evidence that the new incumbent's neighborhood has been searched.
            stop = "max_evaluations"
            break
        complete_scan = attempted - round_start == 2 * (tree.ntips - 3)
        if not improved and complete_scan and verify_neighbors:
            # A local screen is not a full-neighborhood test. Refit every
            # previously screened-out neighbor before claiming completion.
            audit_best = None
            for score, local, lengths, row in neighbors:
                if np.isfinite(row["refitted_log_likelihood"]):
                    continue
                yield "refit"
                try:
                    candidate = cache.materialize(local, lengths)
                    checks += 1
                    row["verified_log_likelihood"] = verify(candidate, score)
                    fit = refit(candidate)
                    checks += 1
                    exact = verify(fit["tree"], fit["log_likelihood"])
                    row.update(refitted_log_likelihood=exact, status="audited")
                    if exact < score - 1e-6:
                        raise ToytreeError(
                            "Full refit reduced the verified candidate likelihood."
                        )
                    if exact > best["log_likelihood"] + improvement_tol and (
                        audit_best is None or exact > audit_best[0]["log_likelihood"]
                    ):
                        audit_best = (fit, row)
                except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                    row.update(status="failed", error=str(exc))
                    errors.append(str(exc))
                    failed = True
                    break
            if audit_best is not None:
                best, row = audit_best
                row.update(accepted=True, status="audit_accepted")
                accepted += 1
                improved = True
            if failed:
                stop = "numerical_failure"
                break
            audit_complete = all(
                np.isfinite(row["refitted_log_likelihood"])
                for _, _, _, row in neighbors
            )
            if not improved and audit_complete:
                stop = "no_improving_refitted_nni"
                break
        elif not improved and complete_scan and not proposals:
            stop = "no_improving_nni"
            break
        elif (
            not improved
            and complete_scan
            and all(
                np.isfinite(row["refitted_log_likelihood"])
                for _, _, _, row in proposals
            )
        ):
            stop = "no_improving_nni"
            break
    return stop
