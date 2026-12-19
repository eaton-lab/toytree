"""Measure refreshing one accepted NNI versus rebuilding directional state.

Run with single-thread BLAS and no concurrent validation processes. This measures
cache maintenance only, not the complete search or its inference quality.
"""

import hashlib
import json
import os
import platform
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration

os.sched_setaffinity(0, {2})
rows = []
with search_configuration(SearchConfig(nni_backend="numba")):
    for ntips, gamma in [(100, False), (100, True), (300, False)]:
        tree = toytree.rtree.unittree(ntips, seed=19).unroot()
        for node in tree[:-1]:
            node._dist *= 0.2
        tree._update()
        model = toytree.infer.NucleotideModel(
            "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
        )
        mix = toytree.infer.SiteRateMixture.discrete_gamma(0.7) if gamma else None
        aln = tree.pcm.simulate_sequence_alignment(
            1000,
            model=model,
            rate_mixture=mix,
            seed=19,
            return_type="alignment",
        )
        for rep in range(-2, 5):
            for mode in ("rebuild", "retain") if rep % 2 else ("retain", "rebuild"):
                cache = EdgeLikelihoodCache(tree, aln, model, rate_mixture=mix)
                local = next(cache.neighborhoods())
                lengths = local.start * 1.1
                before = time.perf_counter()
                if mode == "rebuild":
                    result = cache.materialize(local, lengths)
                    cache = EdgeLikelihoodCache(result, aln, model, rate_mixture=mix)
                else:
                    cache.commit_local(local, lengths)
                elapsed = time.perf_counter() - before
                edge = next(cache.neighborhoods())
                score = float(cache.edge_loglikelihood(edge.u, edge.v) @ cache.counts)
                independent = toytree.infer.sequence_tree_loglikelihood(
                    cache.materialize(),
                    aln,
                    model=model,
                    rate_mixture=mix,
                )
                np.testing.assert_allclose(score, independent, rtol=0, atol=1e-7)
                if rep >= 0:
                    rows.append(
                        dict(
                            ntips=ntips,
                            gamma=gamma,
                            rep=rep,
                            mode=mode,
                            seconds=elapsed,
                            score=score,
                        )
                    )
        print(ntips, gamma, flush=True)
files = [Path("toytree/infer/src/search/_sequence_nni.py"), Path(__file__)]
record = dict(
    rows=rows,
    python=platform.python_version(),
    numpy=np.__version__,
    affinity=sorted(os.sched_getaffinity(0)),
    threads={
        key: os.environ.get(key)
        for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
    },
    sha256={str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
)
Path(__file__).with_suffix(".json").write_text(json.dumps(record, indent=2) + "\n")
