"""Compare recorded ape topologies/support; no branch-length agreement claimed."""

from pathlib import Path

import numpy as np

import toytree


def supports(tree):
    """Enumerate splits by cutting graph edges (independent of inference code)."""
    tips = set(tree.get_tip_labels())
    values = {}
    for node in tree[:-1]:
        seen, stack, names = {node.up}, [node], set()
        while stack:
            cur = stack.pop()
            if cur in seen:
                continue
            seen.add(cur)
            if cur.is_leaf():
                names.add(cur.name)
            stack.extend(cur.children)
            if cur.up is not None:
                stack.append(cur.up)
        other = tips - names
        if min(len(names), len(other)) > 1:
            key = tuple(sorted((tuple(sorted(names)), tuple(sorted(other)))))
            values[key] = node.support
    return values


def main():
    """Check the two recorded threshold comparisons."""
    trees = toytree.mtree(
        ["((a:1,b:1):2,(c:1,(d:1,e:1):1):2);"] * 4
        + ["((a:1,b:1):2,(d:1,(c:1,e:1):1):2);"] * 2
    )
    lines = Path(__file__).with_name("ape-reference.tsv").read_text().splitlines()
    print(lines[0])
    for line in lines[1:]:
        threshold, newick = line.split("\t")
        reference = supports(toytree.tree(newick))
        result = supports(toytree.infer.consensus_tree(trees, float(threshold)))
        assert reference.keys() == result.keys()
        for key in reference:
            np.testing.assert_allclose(reference[key], result[key], rtol=0, atol=1e-12)
        print(f"Threshold {threshold}: topology and split support agree.")


if __name__ == "__main__":
    main()
