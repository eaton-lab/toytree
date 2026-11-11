"""Profile a fixed-topology likelihood fit separately from timing benchmarks."""

import cProfile
import io
import pstats
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import toytree


def run():
    """Record cumulative call costs without modifying the optimizer."""
    tree = toytree.rtree.unittree(30, treeheight=0.1, seed=41)
    rng = np.random.default_rng(41)
    codes = np.tile(rng.integers(0, 4, 500, dtype=np.int8), (30, 1))
    change = rng.random(codes.shape) < 0.05
    codes[change] = (codes[change] + 1) % 4
    alignment = toytree.Alignment(
        np.array(list(b"ACGT"), dtype=np.uint8)[codes].view("S1"),
        names=tree.get_tip_labels(),
    )
    warm = toytree.tree("(a:.1,b:.1,c:.1);")
    warm_alignment = warm.pcm.simulate_sequence_alignment(
        nsites=50, seed=4, return_type="alignment"
    )
    toytree.infer.fit_sequence_tree(warm, warm_alignment)
    profiler = cProfile.Profile()
    profiler.enable()
    fit = toytree.infer.fit_sequence_tree(tree, alignment, full=True)
    profiler.disable()
    stream = io.StringIO()
    stats = pstats.Stats(profiler, stream=stream).strip_dirs()
    stats.sort_stats("cumulative").print_stats(35)
    destination = Path(__file__).with_name("likelihood-profile.txt")
    destination.write_text(
        f"30 taxa, 500 sites, JC69; log likelihood {fit['log_likelihood']}\n"
        f"Solver: {fit['solver']}\n\n" + stream.getvalue()
    )


if __name__ == "__main__":
    run()
