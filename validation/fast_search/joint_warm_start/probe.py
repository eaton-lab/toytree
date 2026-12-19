"""Development-only warm-start experiment; production must use explicit inputs."""
import inspect
import numpy as np
from toytree.infer.src.likelihood import sequence_tree
from toytree.infer.src.likelihood._sequence_parameters import joint_fit as original_joint_fit
from toytree.infer.src.search._sequence_sweep import ArraySweep

original_init = sequence_tree._SequencePruning.__init__
work = []


def context_init(self, tree, *args, **kwargs):
    original_init(self, tree, *args, **kwargs)
    self._warm_experiment_tree = tree


def joint_fit(objective, starts, bounds, initial, ngroups, max_iter, tol, **kwargs):
    # This closure inspection is strictly experimental; it is not an API.
    captured = inspect.getclosurevars(objective).nonlocals
    context, expand, groups = (captured[k] for k in ('context', 'expand', 'groups'))
    tree = context._warm_experiment_tree
    eligible = (not tree.is_rooted() and len(groups) == tree.nnodes - 1
        and all(len(indices) == 1 for _, indices in groups)
        and all(len(n.children) == (3 if n.is_root() else 2)
                for n in tree if not n.is_leaf()))
    row = dict(eligible=eligible, evaluations=0, accepted=False)
    if eligible:
        start = starts[0].copy()
        before = objective(start, False)
        lengths = expand(start)
        worker = ArraySweep(tree, context, lengths)
        for _ in range(min(2, int(max_iter))):
            count = worker.run(bounds[0][1])
            row['evaluations'] += count
            context.evaluations += count * len(context.rate_mixture.rates)
        candidate = start.copy()
        candidate[:ngroups] = [lengths[indices[0]] for _, indices in groups]
        after = objective(candidate, False)
        if np.isfinite(after) and after <= before:
            starts = [candidate, *starts[1:]]
            row['accepted'] = True
        row.update(before=float(before),after=float(after))
        del worker
    work.append(row)
    return original_joint_fit(objective, starts, bounds, initial, ngroups, max_iter, tol, **kwargs)
