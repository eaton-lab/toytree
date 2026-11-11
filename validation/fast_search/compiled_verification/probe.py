"""Pack exactly the same edge factors and reconstruct the reference report."""
import numpy as np
from .kernel import derivative


def run(cache, group, length, bounds, tolerance, baseline):
    model = cache.model
    child = cache.representatives[group]
    edges = [cat[child] for cat in cache.categories]
    factors = tuple(tuple(edge[i] for edge in edges) for i in range(3))
    data = (*factors, np.asarray(cache.mixture.rates), np.asarray(cache.mixture.weights),
            model._eigenvalues, model._eigenvectors, model._pi, cache.context.counts,
            cache.context.unknown, cache.context.nsites)
    row = derivative(float(length), float(bounds[0]), float(bounds[1]), tolerance, baseline, data)
    return dict(estimate=float(row[0]), converged=bool(row[1]),
                stencil={0:'centered',1:'forward',-1:'backward'}[row[2]], step=float(row[3]),
                refinements=int(row[4]), evaluations=int(row[5]),
                successive_difference=float(row[6]), roundoff_estimate=float(row[7]),
                convergence_tolerance=float(tolerance*.1))
