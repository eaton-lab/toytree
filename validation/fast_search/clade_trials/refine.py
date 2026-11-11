"""Experimental starting lengths only: never reuse scores across model changes."""
import numpy as np
from toytree.utils import ToytreeError
from .kernel import refine


def make_refiner():
    seeds = {}
    stats = dict(reused=0, rejected=0, starts=0)

    def refine_local(local, max_length, incumbent):
        cache, model = local.cache, local.cache.model
        local._assert_current()
        version = cache.state.version
        saved = getattr(cache, '_seed_components', None)
        if saved is None or saved[0] != version:
            names = sorted(n.name for n in cache.state.nodes if n.is_leaf())
            taxon_bits = {name: 1 << idx for idx, name in enumerate(names)}
            root = cache.state.root
            parent = {root: -1}
            order = [root]
            for node in order:
                for child in cache.state.neighbors(node):
                    if child != parent[node]:
                        parent[int(child)] = node
                        order.append(int(child))
            below = {}
            messages = {}
            all_tips = (1 << len(names)) - 1
            for node in reversed(order):
                item = cache.state.nodes[node]
                bits = taxon_bits[item.name] if item.is_leaf() else 0
                for child in cache.state.neighbors(node):
                    if child != parent[node]:
                        bits |= below[int(child)]
                below[node] = bits
                if parent[node] >= 0:
                    messages[node, parent[node]] = bits
                    messages[parent[node], node] = all_tips ^ bits
            saved = (version, messages)
            cache._seed_components = saved
        bits = tuple(saved[1][i,p] for i,p in zip(local.clades, (local.u,local.u,local.v,local.v)))
        a,b,c,d = local.order
        pairing = tuple(sorted((tuple(sorted((bits[a],bits[b]))), tuple(sorted((bits[c],bits[d]))))))
        key = (tuple(sorted(bits)), pairing)
        start = np.clip(local.start, 0.0, max_length)
        stored = seeds.get(key)
        prior = None if stored is None else np.array([stored[bit] for bit in bits] + [stored['central']])
        stats['starts'] += 1
        if prior is not None:
            prior = np.clip(prior, 0.0, max_length)
            # Reevaluate both starts under current messages/model. Do not reuse
            # any score or derivative from the preceding scan.
            fresh_score = local.evaluate(start, False)[0]
            prior_score = local.evaluate(prior, False)[0]
            if np.isfinite(prior_score) and prior_score >= fresh_score:
                start = prior
                stats['reused'] += 1
            else:
                stats['rejected'] += 1
        output = start.copy()
        constants = (np.asarray(cache.mixture.rates), np.asarray(cache.mixture.weights),
                     model._eigenvalues, model._eigenvectors, model._pi, model._q,
                     model._q @ model._q, cache.counts, cache.unknown, cache.nsites)
        values, score, calls, status, sweeps = refine(tuple(local.sides), local.logs,
            np.asarray(local.order), start, max_length, incumbent, constants, output)
        local.evaluations += calls
        if status or not np.isfinite(score):
            raise ToytreeError('Warm local refinement lost numerical precision.')
        seeds[key] = {bit: float(length) for bit,length in zip(bits, output[:4])}
        seeds[key]['central'] = float(output[4])
        return values, score, sweeps
    return refine_local, stats
