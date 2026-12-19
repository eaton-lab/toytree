"""Unvalidated birth–death research prototypes; not part of the PCM API."""

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from toytree import ToyTree


def get_prob_dist_of_ntips(
    n_starting_tips: int = 1,
    time: float = 1,
    speciation_rate: float = 0.5,
    extinction_rate: float = 0.5,
    n_max_tips: int = 500,
) -> np.ndarray:
    """Return probability distribution of a b-d model ending in ntips.

    References
    ----------
    - Harmon Chapter 10 (section 10.2)
    - Foote et al. (1999)
    """
    raise NotImplementedError("Unvalidated birth–death research prototype.")


def get_net_diversification_rate(
    ntips: int,
    age: float,
    stem: bool = True,
    relative_extinction_rate: float = 0,
) -> float:
    r"""

    $r_{stem} = \frac{ln(n)}{t_{stem}}$
    $r_{crown} = \frac{ln(n) - ln(2)}{t_{crown}}$

    Parameters
    ----------
    ntips: int
        The size of the clade.
    age: float
        The age of the clade.
    stem: bool
        True if age represents stem age, else False if crown age.
    relative_extinction_rate: float
        Estimate of (extinction rate / speciation rate).

    References
    ----------
    - Magallon and Sanderson (2001)
    - Harmon chapter 11
    """
    ext = relative_extinction_rate
    if stem:
        if relative_extinction_rate:
            return np.log(ntips * (1 - ext) + ext) / age
        return np.log(ntips) / age
    if relative_extinction_rate:
        inner1 = (ntips * (1 - ext**2)) / 2
        inner2 = 2 * ext
        inner3a = 1 - ext
        inner_inner = (ntips * ext**2) - (8 * ext) + (2 * ntips * ext) + ntips
        inner3b = np.sqrt(ntips * inner_inner)
        inner3 = (inner3a * inner3b) / 2
        return (np.log(inner1 + inner2 + inner3) - np.log(2)) / age
    return (np.log(ntips) - np.log(2)) / age


def get_birth_death_likelihood(
    tree: ToyTree,
    speciation_rate: float,
    extinction_rate: float,
    time_to_present: float,
    time_to_root: float,
    condition_on_tree_existence: bool = True,
) -> float:
    """...

    Example
    -------
    >>> # get edge lengths from a tree
    >>> edges = tree.get_node_data("dist")
    >>> get_birth_death_likelihood()

    References
    ----------
    - Harmon Chapter 11
    - Nee et al. (1994)
    - Maddison
    - Morlon et al. 2011
    - Stadler 2013a
    """
    raise NotImplementedError("Unvalidated birth–death research prototype.")
    # return lik / λ[1 − E(troot)]**2


def fit_birth_death_model(
    tree: ToyTree,
):
    raise NotImplementedError("Unvalidated birth–death research prototype.")
