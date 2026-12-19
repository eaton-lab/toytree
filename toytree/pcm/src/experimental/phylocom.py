#!/usr/bin/env python

"""Unvalidated community simulation research; not a public PCM API.

This simulator is retained for separate review. It is not a supported
community-inference API.

References
----------
- https://pedrohbraga.github.io/CommunityPhylogenetics-Workshop/CommunityPhylogenetics-Workshop.html#within-assemblage-phylogenetic-structure
- https://phylodiversity.net/
- https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.13471
- Cavender‐Bares, J. , Kozak, K. H., Fine, P. V. and Kembel, S. W.
(2009), The merging of community ecology and phylogenetic biology.
Ecology Letters, 12: 693-715. doi:10.1111/j.1461-0248.2009.01314.x

PSV and PGLMM methods
---------------------
- Ives and Helmus 2011
- Helmus M.R., Bland T.J., Williams C.K. & Ives A.R. (2007)
  Phylogenetic measures of biodiversity. American Naturalist,
  169, E68-E83
- TODO: phylogenetic entropy, Allen et al. 2009

Validation
----------
Following the methods in this paper
- https://link.springer.com/chapter/10.1007/978-3-662-43550-2_19
which cites Cadotte et al. for the approach, we can simulate
communities, compute N different statistics, and perform clustering
on the outputs to show how similar the results of different metrics
are.


For textbook:
- Faith: goal is to maximize conservation of features.
"""

from typing import Optional

import numpy as np
import pandas as pd

from toytree.core import ToyTree
from toytree.pcm import get_vcv_matrix_from_tree


# TODO: simulate abundances as lognormally distributed?
def simulate_community_data(
    tree: ToyTree,
    scalar: float = 0,
    size: int = 1,
    seed: Optional[int] = None,
) -> pd.DataFrame:
    r"""Return a binary (nsites, nspecies) community data matrix.

    Simulate communities under phylogenetic attraction or repulsion.
    A VCV is generated from the tree; a scalar (c) is positive
    for phylogenetic attraction, or negative for repulsion. Phylo
    effects are modeled by a Cholesky decomposition of the VCV if
    scalar is positive, or of the inverse of VCV if negative. Random
    values are drawn from a normal distribution (R), and the
    prob of species occurrence is logistic with probability:

    $$ p = \frac{e^{cLR}}{(1 + e^{cLR})} $$

    A pandas.DataFrame is returned with N (size) sites and one column per
    tip species. Empty communities are possible under the Bernoulli draws.

    Parameters
    ----------
    tree: ToyTree
        A toytree with edge lengths from which a variance-covariance
        matrix will be calculated.
    scalar: float
        A constant scalar representing the strength of phylogenetic
        effects. Positive value is attraction, negative is repulsion.
    size: int
        Number of replicate communities (sites) to simulate.
    seed: int or None
        A seed for the numpy random number generator.
    """
    rng = np.random.default_rng(seed)
    vcv = get_vcv_matrix_from_tree(tree)
    vcv = np.linalg.inv(vcv) if scalar < 0 else vcv
    l_mat = np.linalg.cholesky(vcv)
    communities = []
    for _ in range(size):
        r_mat = rng.normal(size=vcv.shape[0])
        inner = np.exp(scalar * np.dot(l_mat, r_mat))
        probs = inner / (1 + inner)
        comm = rng.binomial(n=1, p=probs)
        communities.append(comm)
    names = tree.get_tip_labels()
    return pd.DataFrame(columns=names, data=communities)
