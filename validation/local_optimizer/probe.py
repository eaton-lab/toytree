"""Compare compiled optimization with existing fully verified local fits."""

import json
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from validation.local_optimizer.kernel import objective, optimize


def prepare(proposal):
    """Borrow immutable local arrays and retain the existing mixture semantics."""
    cache = proposal.cache
    model = cache.model
    return (
        tuple(proposal.sides),
        proposal.logs,
        np.asarray(proposal.order),
        np.asarray(cache.mixture.rates),
        np.asarray(cache.mixture.weights),
        cache.counts,
        cache.unknown,
        model._pi,
        model._q,
        model._eigenvalues,
        model._eigenvectors,
        cache.nsites,
    )


def main():
    """Record convergence and accuracy before considering any integration."""
    rows = []
    for family in ("JC69", "HKY85"):
        tree = toytree.rtree.unittree(12, seed=12).unroot()
        for node in tree:
            node._dist *= 0.2
        tree._update()
        options = (
            {}
            if family == "JC69"
            else dict(kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3])
        )
        model = toytree.infer.NucleotideModel(family, **options)
        alignment = tree.pcm.simulate_sequence_alignment(
            1000, model=model, seed=8, return_type="alignment"
        )
        cache = EdgeLikelihoodCache(
            tree, alignment, model, "likelihood", backend="numba"
        )
        proposals = list(cache.neighborhoods())[:8]
        data = prepare(proposals[0])
        optimize(proposals[0].start, 10.0, 200, 1e-8, data)
        for proposal in proposals:
            data = prepare(proposal)
            expected = proposal.evaluate(proposal.start)
            observed = objective(proposal.start, data)
            np.testing.assert_allclose(
                observed[0], -expected[0] / cache.nsites, rtol=0, atol=1e-12
            )
            np.testing.assert_allclose(
                observed[1], -expected[1] / cache.nsites, rtol=1e-10, atol=1e-10
            )
            begin = time.perf_counter()
            result = optimize(proposal.start, 10.0, 200, 1e-8, data)
            elapsed = time.perf_counter() - begin
            begin = time.perf_counter()
            lengths, score = proposal.fit(10.0, 200, 1e-7)
            reference_seconds = time.perf_counter() - begin
            check = proposal.evaluate(result[0])[0]
            rows.append(
                dict(
                    model=family,
                    seconds=elapsed,
                    reference_seconds=reference_seconds,
                    success=bool(result[3]),
                    evaluations=int(result[4]),
                    iterations=int(result[5]),
                    score=-float(result[1]) * cache.nsites,
                    checked=check,
                    reference_score=score,
                )
            )
    Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
