"""Compare full verified empirical searches with frozen and production NNI."""

import json
import os
from pathlib import Path

import numpy as np

from toytree.infer.src.search import _sequence_resume
from toytree.infer.src.search import sequence_joint_search
from toytree.infer.src.search import sequence_search
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from validation.empirical_search.study import run
from validation.inference_cleanup.import_snapshot import load_snapshot
OldCache = load_snapshot('validation.nni_engine.reference_nni').EdgeLikelihoodCache


class ReferenceCache(OldCache):
    """Allow the historical cache to run within the current search driver."""

    def invalidate(self):
        """Old searches simply discarded the cache at this boundary."""
        pass  # Prechange search discarded the cache without explicit invalidation.


def main():
    """Time repeated searches and independently verify equivalent endpoints."""
    records = []
    reference = None
    try:
        for backend in ("before", "numpy", "numba"):
            os.environ["TOYTREE_NNI_BACKEND"] = (
                backend if backend != "before" else "numpy"
            )
            for module in (sequence_search, sequence_joint_search, _sequence_resume):
                module.EdgeLikelihoodCache = (
                    ReferenceCache if backend == "before" else EdgeLikelihoodCache
                )
            run(("woodmouse", "distance", "small"))  # Warm-up, including JIT.
            for repeat in range(3):
                result = run(("woodmouse", "distance", "small"))
                assert result["status"] == "returned", result
                if reference is None:
                    reference = result
                assert result["topology_id"] == reference["topology_id"]
                assert result["stop"] == reference["stop"]
                np.testing.assert_allclose(
                    result["score"], reference["score"], atol=1e-7, rtol=0
                )
                result.update(backend=backend, repeat=repeat)
                records.append(result)
                print(backend, repeat, result["seconds"], result["score"], flush=True)
    finally:
        for module in (sequence_search, sequence_joint_search, _sequence_resume):
            module.EdgeLikelihoodCache = EdgeLikelihoodCache
    Path(__file__).with_name("search_results.json").write_text(
        json.dumps(records, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
