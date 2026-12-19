"""Prototype alternating warm start; unchanged joint optimizer certifies it."""
import inspect
import numpy as np
from scipy.optimize import minimize
from toytree.infer.src.likelihood import sequence_tree
from toytree.infer.src.likelihood._sequence_parameters import joint_fit as original_joint_fit
from toytree.infer.src.search._sequence_sweep import ArraySweep

original_init = sequence_tree._SequencePruning.__init__
work = []


def context_init(self, tree, *args, **kwargs):
    original_init(self, tree, *args, **kwargs)
    self._warm_experiment_tree = tree


def joint_fit(objective, starts, bounds, initial, ngroups, max_iter, tol, **kwargs):
    captured = inspect.getclosurevars(objective).nonlocals
    context, expand, groups = (captured[k] for k in ('context', 'expand', 'groups'))
    tree = context._warm_experiment_tree
    eligible = (not tree.is_rooted() and len(groups) == tree.nnodes - 1
        and all(len(indices) == 1 for _, indices in groups)
        and all(len(n.children) == (3 if n.is_root() else 2)
                for n in tree if not n.is_leaf()))
    row = dict(eligible=eligible, evaluations=0, model_evaluations=0, accepted=False)
    if eligible:
        candidate = starts[0].copy()
        before = current = objective(candidate, False)
        for _ in range(min(2, int(max_iter))):
            lengths = expand(candidate)
            worker = ArraySweep(tree, context, lengths)
            count = worker.run(bounds[0][1])
            row['evaluations'] += count
            context.evaluations += count * len(context.rate_mixture.rates)
            proposal = candidate.copy()
            proposal[:ngroups] = [lengths[indices[0]] for _, indices in groups]
            score = objective(proposal, False)
            if np.isfinite(score) and score <= current:
                candidate, current = proposal, score
            del worker

            def model_objective(parameters):
                values = candidate.copy()
                values[ngroups:] = parameters
                row['model_evaluations'] += 1
                value, gradient = objective(values, True)
                return value, gradient[ngroups:]

            fit = minimize(model_objective, candidate[ngroups:], jac=True,
                bounds=bounds[ngroups:], method='L-BFGS-B',
                options=dict(maxiter=min(4,int(max_iter)), gtol=tol*.1, ftol=1e-14, maxls=50))
            proposal = candidate.copy()
            proposal[ngroups:] = fit.x
            score = objective(proposal, False)
            if np.isfinite(score) and score <= current:
                candidate, current = proposal, score
            # Restore the exact retained model before the next branch sweep.
            objective(candidate, False)
        if np.isfinite(current) and current <= before:
            starts = [candidate, *starts[1:]]
            row['accepted'] = True
        row.update(before=float(before),after=float(current))
    work.append(row)
    return original_joint_fit(objective, starts, bounds, initial, ngroups, max_iter, tol, **kwargs)
