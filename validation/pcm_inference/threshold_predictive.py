"""Reproducible threshold posterior predictive checks (validation helpers).

These helpers are not a new public PCM API. Tutorials show the corresponding
short workflow explicitly so users can adapt the discrepancy to their question.
"""

import numpy as np
import pandas as pd


def nearest_tip_pairs(tree, observed=None):
    """Return unique nearest-neighbor pairs among a fixed observed subset of tips.

    Distances are patristic; ties use the first tip in tree order. The mask is
    selected once from the real observations, never from a predictive replicate.
    At least two observed tips are required. Pair identities, not their number,
    carry the phylogenetic information used by this particular discrepancy.
    """
    mask = np.ones(tree.ntips, bool) if observed is None else np.asarray(observed, bool)
    if mask.shape != (tree.ntips,) or mask.sum() < 2:
        raise ValueError("At least two observed tips in tree order are required.")
    tips = np.flatnonzero(mask)
    distance = tree.distance.get_tip_distance_matrix()[np.ix_(tips, tips)].copy()
    np.fill_diagonal(distance, np.inf)
    neighbors = tips[np.argmin(distance, axis=1)]
    return np.unique(np.sort(np.column_stack((tips, neighbors)), axis=1), axis=0)


def discordance(states, pairs):
    """Fraction of the fixed close-tip pairs occupying different categories."""
    states = np.asarray(states)
    return np.mean(states[..., pairs[:, 0]] != states[..., pairs[:, 1]], axis=-1)


def posterior_predictive(tree, fit, nsims=100, seed=None):
    """Draw new characters using paired posterior parameters on the fitted tree.

    This conditions on each sampled root, diffusion one, and the supplied tree
    and regime map. Fresh branch innovations are generated without conditioning
    on observed tips or copying their fitted latent liabilities. Root, cuts,
    alpha and all optima come from one chain/draw pair, selected with replacement.
    Returns tip labels (replicate, tip), sampled indices, and simulated liabilities
    in the same shape. The caller must supply the original fitted tree and check
    its fit's sampling diagnostics; this validation helper does not fit a model.
    """
    if isinstance(nsims, bool) or not isinstance(nsims, (int, np.integer)) or nsims < 1:
        raise ValueError("nsims must be a positive integer.")
    if not fit.complete:
        raise ValueError("Posterior predictive simulation requires complete draws.")
    rng = np.random.default_rng(seed)
    indices, states, liabilities = [], [], []
    for _ in range(nsims):
        chain = int(rng.integers(fit.root_draws.shape[0]))
        draw = int(rng.integers(fit.root_draws.shape[1]))
        settings = {}
        if fit.process_draws is not None:
            settings = dict(model="ou", alpha=fit.alpha_draws[chain, draw])
            if fit.regime_supplied:
                settings.update(
                    regime=pd.Series([fit.regime_labels[i] for i in fit.regime_codes]),
                    optimum=dict(
                        zip(fit.regime_labels, fit.optimum_draws[chain, draw])
                    ),
                )
            else:
                settings["optimum"] = fit.optimum_draws[chain, draw, 0]
        simulated = tree.pcm.simulate_discrete_threshold_trait(
            thresholds=fit.threshold_draws[chain, draw],
            root_state=fit.root_draws[chain, draw],
            sigma2=1.0,
            state_labels=fit.state_labels,
            tips_only=True,
            name="state",
            seed=rng,
            **settings,
        )
        indices.append((chain, draw))
        states.append(simulated.state.to_numpy())
        liabilities.append(simulated.state_liability.to_numpy())
    return dict(
        states=np.asarray(states),
        liabilities=np.asarray(liabilities),
        indices=np.asarray(indices),
    )
