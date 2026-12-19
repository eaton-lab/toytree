"""Check optimized R solutions against enumeration and the fixed-Q evaluator."""

import numpy as np
import pandas as pd
import pytest

from validation.pcm_inference.analysis.compare_hidden_optimizers import (
    FIXTURES,
    case_inputs,
    compound_q,
    enumerated_hidden_likelihood,
)

REFERENCES = pd.read_csv(FIXTURES / "r_hidden_optimized_cases.csv")


@pytest.mark.parametrize("case", REFERENCES.case.tolist())
def test_optimized_corhmm_solution_has_the_same_exact_objective(case):
    """Verify objective evaluation without asserting a global optimizer result."""
    row = REFERENCES.set_index("case").loc[case]
    tree, observations, prior = case_inputs(case)
    q = compound_q(row.observed_H1, row.observed_H2, row.hidden_rate)
    values = np.array([row.observed_H1, row.observed_H2, row.hidden_rate])
    assert np.all((values >= row.lower_bound) & (values <= row.upper_bound))
    independent = enumerated_hidden_likelihood(tree, observations, q, prior)
    fit = tree.pcm.fit_discrete_hidden_ctmc(
        observations,
        2,
        model="ER",
        hidden_model="SYM",
        fixed_rates=q,
        root_prior=prior,
    )
    assert fit.nparams == 0
    assert independent == pytest.approx(row.log_likelihood, abs=1e-9, rel=0)
    assert fit.log_likelihood == pytest.approx(independent, abs=1e-12, rel=0)
