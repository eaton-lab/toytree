"""Run existing independent pruning checks against the binary prototype."""

import pytest

from toytree.infer.src.likelihood import _sequence_pruning_numba as kernel
from validation.reverse_contraction.binary import reverse

if __name__ == "__main__":
    previous = kernel.reverse
    kernel.reverse = reverse
    try:
        status = pytest.main(
            [
                "tests/infer/test_pruning_workspace.py",
                "tests/infer/test_sequence_gradients.py",
                "tests/infer/test_sequence_parameters.py",
                "tests/infer/test_joint_verification.py",
                "-q",
            ]
        )
    finally:
        kernel.reverse = previous
    raise SystemExit(status)
