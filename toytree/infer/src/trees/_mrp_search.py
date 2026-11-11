"""Compact unrooted search with exact directional binary Sankoff messages."""

from collections import OrderedDict
from time import perf_counter

import numpy as np

from toytree.core import Node, ToyTree


def lift(cost):
    """Add a unit-cost edge, conditional on its other endpoint's state."""
    return np.minimum(cost, cost.min(axis=1)[:, None] + 1)


def edges(graph):
    """Enumerate undirected edges deterministically."""
    return [(u, v) for u in sorted(graph) for v in graph[u] if u < v]


def schedule(graph):
    """Orient a compact graph for iterative passes without recursion."""
    root = min(graph)
    parent, order = {root: None}, [root]
    for node in order:
        for child in graph[node]:
            if child != parent[node]:
                parent[child] = node
                order.append(child)
    return parent, order


def topology_key(graph, ntips):
    """Represent a topology by its taxon mask and nontrivial split bitsets."""
    parent, order = schedule(graph)
    masks = {}
    for node in reversed(order):
        masks[node] = (1 << node) if node < ntips else 0
        for child in graph[node]:
            if parent.get(child) == node:
                masks[node] |= masks[child]
    universe = masks[order[0]]
    splits = set()
    for node in order[1:]:
        mask = masks[node]
        other = universe ^ mask
        if mask.bit_count() >= 2 and other.bit_count() >= 2:
            splits.add(min(mask, other))
    return universe, frozenset(splits)


def messages(graph, tips):
    """Compute both directed costs and taxon masks on every edge in O(nm)."""
    parent, order = schedule(graph)
    costs, masks = {}, {}
    for node in reversed(order[1:]):
        up = parent[node]
        children = [c for c in graph[node] if c != up]
        costs[node, up] = (
            tips[node].copy()
            if node in tips
            else sum(lift(costs[c, node]) for c in children)
        )
        mask = (1 << node) if node in tips else 0
        for child in children:
            mask |= masks[child, node]
        masks[node, up] = mask
    for node in order:
        for child in graph[node]:
            if parent.get(child) != node:
                continue
            others = [c for c in graph[node] if c != child]
            costs[node, child] = (
                tips[node].copy()
                if node in tips
                else sum(lift(costs[c, node]) for c in others)
            )
            mask = (1 << node) if node in tips else 0
            for other in others:
                mask |= masks[other, node]
            masks[node, child] = mask
    return costs, masks


def pattern_scores(graph, tips):
    """Independent full-graph message score, also used for SPR candidates."""
    costs, _ = messages(graph, tips)
    u, v = edges(graph)[0]
    return (costs[u, v] + lift(costs[v, u])).min(axis=1)


def insert(graph, u, v, tip, junction):
    """Insert a taxon by subdividing one edge."""
    result = dict(graph)
    result[u] = tuple(junction if x == v else x for x in graph[u])
    result[v] = tuple(junction if x == u else x for x in graph[v])
    result[junction] = (u, v, tip)
    result[tip] = (junction,)
    return result


def swap(graph, u, v, b, c):
    """Apply NNI without modifying the source graph."""
    result = dict(graph)
    for node, old, new in ((u, b, c), (v, c, b), (b, u, v), (c, v, u)):
        result[node] = tuple(new if x == old else x for x in graph[node])
    return result


def nni_candidates(graph, tips, key):
    """Yield keys, exact per-pattern scores, and lazy NNI graph constructors."""
    costs, masks = messages(graph, tips)
    universe, splits = key
    for u, v in edges(graph):
        if len(graph[u]) != 3 or len(graph[v]) != 3:
            continue
        a, b = sorted(x for x in graph[u] if x != v)
        c, d = sorted(x for x in graph[v] if x != u)
        old = min(masks[u, v], masks[v, u])
        for moved, other in ((c, d), (d, c)):
            mask = masks[a, u] | masks[moved, v]
            newkey = (universe, (splits - {old}) | {min(mask, universe ^ mask)})
            left = lift(costs[a, u]) + lift(costs[moved, v])
            right = lift(costs[b, u]) + lift(costs[other, v])
            scores = (left + lift(right)).min(axis=1)
            yield (
                newkey,
                scores,
                lambda u=u, v=v, b=b, moved=moved: swap(graph, u, v, b, moved),
            )


def spr_proposals(graph, rng, limit):
    """Sample bounded oriented subtree prune/regraft proposals, suppressing cuts."""
    pairs = [(u, v) for u in graph for v in graph[u] if len(graph[v]) == 3]
    for _ in range(limit):
        u, v = pairs[int(rng.integers(len(pairs)))]
        pruned, stack = set(), [u]
        while stack:
            node = stack.pop()
            if node in pruned:
                continue
            pruned.add(node)
            stack.extend(c for c in graph[node] if c != v and c not in pruned)
        a, b = [c for c in graph[v] if c != u]
        reduced = dict(graph)
        reduced[a] = tuple(b if c == v else c for c in graph[a])
        reduced[b] = tuple(a if c == v else c for c in graph[b])
        del reduced[v]
        destinations = [
            (x, y)
            for x, y in edges(reduced)
            if x not in pruned and y not in pruned and {x, y} != {a, b}
        ]
        if not destinations:
            continue
        x, y = destinations[int(rng.integers(len(destinations)))]
        reduced[x] = tuple(v if c == y else c for c in reduced[x])
        reduced[y] = tuple(v if c == x else c for c in reduced[y])
        reduced[v] = (u, x, y)
        yield reduced


def to_tree(graph, labels):
    """Materialize only retained results, with unit placeholder lengths."""
    root = min(n for n in graph if n >= len(labels))
    parent, order = {root: None}, [root]
    for node in order:
        for child in sorted(graph[node]):
            if child != parent[node]:
                parent[child] = node
                order.append(child)
    nodes = {
        n: Node(name=labels[n] if n < len(labels) else "", dist=1, support=np.nan)
        for n in order
    }
    for node in order[1:]:
        nodes[parent[node]]._add_child(nodes[node])
    nodes[root]._dist = 0
    return ToyTree(nodes[root])


class BudgetStop(Exception):
    """Stop a local allocation without losing globally retained candidates."""


class Search:
    """Bounded vector cache and original-objective candidate bookkeeping."""

    def __init__(self, scorer, rng, budget, max_time, max_trees):
        self.scorer, self.rng, self.budget = scorer, rng, budget
        self.ntips = len(scorer.labels)
        self.tips = {
            i: np.column_stack(
                (scorer.patterns[:, i] == 1, scorer.patterns[:, i] == 0)
            ).astype(np.int32)
            for i in range(self.ntips)
        }
        self.begin, self.max_time = perf_counter(), max_time
        self.count, self.cache_bytes, self.hits = 0, 0, 0
        self.cache = OrderedDict()
        self.best, self.winners, self.best_keys = float("inf"), {}, set()
        self.max_trees, self.history, self.phase = max_trees, [], "start"
        self.bound = budget

    def timed_out(self):
        return (
            self.max_time is not None and perf_counter() - self.begin >= self.max_time
        )

    def evaluate(self, key, scores, graph, weights, register=True, reserve=0):
        if self.timed_out():
            raise BudgetStop
        if key in self.cache:
            vector = self.cache.pop(key)
            self.cache[key] = vector
            self.hits += 1
        else:
            if self.count >= self.bound - reserve:
                raise BudgetStop
            vector = scores() if callable(scores) else scores
            vector = np.asarray(vector, dtype=np.int32)
            self.count += 1
            if vector.nbytes <= 32 * 1024**2:
                while self.cache and self.cache_bytes + vector.nbytes > 32 * 1024**2:
                    _, removed = self.cache.popitem(last=False)
                    self.cache_bytes -= removed.nbytes
                self.cache[key] = vector
                self.cache_bytes += vector.nbytes
        if register:
            original = int(vector.astype(np.int64) @ self.scorer.weights)
            if original < self.best:
                self.best, self.winners, self.best_keys = original, {}, set()
                self.history.append(
                    dict(
                        score=original,
                        evaluations=self.count,
                        seconds=perf_counter() - self.begin,
                        phase=self.phase,
                    )
                )
            if original == self.best and key not in self.best_keys:
                self.best_keys.add(key)

                def rank(k):
                    return tuple(sorted(k[1]))

                if len(self.winners) < self.max_trees:
                    self.winners[key] = graph() if callable(graph) else dict(graph)
                else:
                    worst = max(self.winners, key=rank)
                    if rank(key) < rank(worst):
                        del self.winners[worst]
                        self.winners[key] = graph() if callable(graph) else dict(graph)
        return int(vector.astype(np.int64) @ weights)

    def start(self, method):
        reserve = max(1, (self.bound - self.count) // 2)
        order = list(map(int, self.rng.permutation(self.ntips)))
        graph = {self.ntips: tuple(order[:3])}
        graph.update({i: (self.ntips,) for i in order[:3]})
        for junction, tip in enumerate(order[3:], self.ntips + 1):
            choices = edges(graph)
            chosen = choices[int(self.rng.integers(len(choices)))]
            candidate = insert(graph, *chosen, tip, junction)
            if (
                method == "stepwise"
                and self.count < self.bound - reserve
                and not self.timed_out()
            ):
                costs, _ = messages(graph, self.tips)
                best, ties = float("inf"), 0
                for u, v in choices:
                    trial = insert(graph, u, v, tip, junction)
                    key = topology_key(trial, self.ntips)

                    def values():
                        return (
                            lift(costs[u, v]) + lift(costs[v, u]) + lift(self.tips[tip])
                        ).min(axis=1)

                    try:
                        value = self.evaluate(
                            key,
                            values,
                            trial,
                            self.scorer.weights,
                            register=False,
                            reserve=reserve,
                        )
                    except BudgetStop:
                        break
                    if value < best:
                        best, candidate, ties = value, trial, 1
                    elif value == best:
                        ties += 1
                        if self.rng.integers(ties) == 0:
                            candidate = trial
            graph = candidate
        return graph

    def descend(self, graph, weights):
        self.current = graph
        key = topology_key(graph, self.ntips)
        score = self.evaluate(
            key, lambda: pattern_scores(graph, self.tips), graph, weights
        )
        moves = 0
        while True:
            selected, selected_key, best = None, key, score
            for newkey, vector, factory in nni_candidates(graph, self.tips, key):
                value = self.evaluate(newkey, vector, factory, weights)
                if value < best:
                    selected, selected_key, best = factory, newkey, value
            if selected is None:
                return graph, score, moves
            graph, key, score = selected(), selected_key, best
            self.current = graph
            moves += 1
