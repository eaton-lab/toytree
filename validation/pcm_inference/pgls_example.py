"""Frozen teaching data and fit runner, separate from the recovery study."""

import numpy as np
import pandas as pd

import toytree


def example():
    """Return the fixed teaching tree and simulated trait table."""
    tree = toytree.rtree.birth_death_conditioned_tree(64, crown_age=10, seed=7107)
    # Simulate log body mass, then a response conditional on that predictor.
    x = tree.pcm.simulate_pgls_trait(
        "x ~ 1", betas={"Intercept": 0}, sigma2=1, lambda_=0.8, seed=7108
    )
    data = pd.DataFrame({"log_mass": np.asarray(x)}, index=tree.get_tip_labels())
    data.log_mass = (data.log_mass - data.log_mass.mean()) / data.log_mass.std()
    data["log_rate"] = tree.pcm.simulate_pgls_trait(
        "log_rate ~ log_mass",
        data=data,
        betas={"Intercept": 0.3, "log_mass": 0.8},
        sigma2=0.5,
        lambda_=0.9,
        seed=7109,
    )
    return tree, data
