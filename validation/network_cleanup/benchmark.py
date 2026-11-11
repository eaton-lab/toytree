"""Compare warmed parser cost against a saved pre-cleanup parser module.

Usage: python validation/network_cleanup/benchmark.py /tmp/before_parser.py
The baseline module is trusted local source extracted from the cleanup snapshot.
"""

import importlib.util
import json
import statistics
import sys
import timeit
from pathlib import Path

import toytree
from toytree.network import parse_network


def main():
    spec = importlib.util.spec_from_file_location("network_baseline", sys.argv[1])
    baseline = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = baseline
    spec.loader.exec_module(baseline)
    results = {}
    for ntips in [10, 100, 1000]:
        source = toytree.rtree.random_topology(ntips, seed=123).write()
        # One hybrid within a small clade, beside an independently generated tree.
        text = "(" + source[:-1] + ",((x,#H1:0.1::0.2),(y:0.2)#H1:0.8));"
        case = {}
        for name, fn in [("before", baseline.parse_network), ("after", parse_network)]:
            fn(text)
            samples = timeit.repeat(lambda: fn(text), repeat=9, number=10)
            case[name + "_median_ms"] = statistics.median(samples) * 100
        case["ratio"] = case["after_median_ms"] / case["before_median_ms"]
        results[str(ntips)] = case
    Path("validation/network_cleanup/performance.json").write_text(
        json.dumps(results, indent=2) + "\n"
    )
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
