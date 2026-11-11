# Inherited birth–death research sketches

These sketches were formerly embedded below the public equal-splits functions
in `diversification/diversification.py`. They are retained for separate scientific
review, not treated as validated likelihoods. The old distribution function used
undefined `j` and `sumprob`; the likelihood function returned a rate estimate in
one branch and no value in another. Their callable counterparts now raise
`NotImplementedError`. The net-diversification formula remains available privately
for research, with its original assumptions and no new validation claim.

The original derivation code follows verbatim; the pre-cleanup snapshot also
contains the complete source. References and comments are inherited, not fresh
verification of these formulas.

```python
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
    net_div = speciation_rate - extinction_rate
    rel_ext = extinction_rate / speciation_rate

    # the prob that any particular lineage has gone extinct before t
    def alpha(time):
        return (rel_ext * ((np.exp(net_div) * time) - 1)) / (
            np.exp(net_div) * time - rel_ext
        )

    # ...
    def beta(time):
        return (np.exp(net_div) * time - 1) / (np.exp(net_div) * time - rel_ext)

    # a simpler set of equations can be used when n_starting=1
    # p0t = alpha(0) ** n_starting_tips
    # pnt = (1 - alpha(t)) * (1 - beta(t)) * beta(t) ** ()

    # UNFINISHED...
    jvals = np.arange(1, min(n_starting_tips, n_max_tips))
    j_choose_n0 = sum(1 for i in combinations(range(n_starting_tips), j) if i)

    j_minus_one = sum(1 for i in combinations(range(n_max_tips - 1), j - 1) if i)
    aterm = alpha(time) ** (n_starting_tips - j)
    bterm = beta(time) ** (n_max_tips - j)
    sumprob += (
        j_choose_n0
        * j_minus_one
        * aterm
        * bterm
        * ((1 - alpha(time)) * (1 - beta(time))) ** j
    )
    pnt = None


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
    if not extinction_rate:
        return (tree.ntips - 1) / sum(i.dist for i in tree)

    # final likelihood equation is Harmon 11.18 - 11.19
    lik = "..."
    # return lik / λ[1 − E(troot)]**2


def fit_birth_death_model(
    tree: ToyTree,
):
    pass


```
