"""Paired complete fixed-topology parameter fits with independent scoring."""

import json
import os
import time
from pathlib import Path
from unittest.mock import patch

import numpy as np
import toytree
from toytree.infer.src.likelihood import sequence_tree
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration
from .experiment import joint_fit, original_joint

os.sched_setaffinity(0, {2})
cases = json.loads(Path('validation/fast_search/inputs/manifest.json').read_text())
rows = []
for idx in (0, 4, 2):
    case = cases[idx]
    tree = toytree.tree(case['start'])
    alignment = toytree.io.read_alignment(case['fasta'])
    model = toytree.infer.NucleotideModel(case['model'], **case['generating_parameters'])
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(case['alpha']) if case['alpha'] else None
    for rep in range(-1, 3):
        for mode in (['original','curvature'] if rep % 2 else ['curvature','original']):
            with patch.object(sequence_tree, 'joint_fit', original_joint if mode == 'original' else joint_fit), search_configuration(SearchConfig(pruning_backend='numba', branch_backend='coordinate', joint_starts='first_verified')):
                before = time.perf_counter()
                result = toytree.infer.fit_sequence_tree(
                    tree, alignment, model=model, rate_mixture=mixture,
                    fit_parameters=('kappa','base_frequencies') if case['model']=='HKY85' else ('exchangeabilities','base_frequencies'),
                    fit_alpha=bool(case['alpha']), full=True)
                elapsed = time.perf_counter() - before
            with search_configuration(SearchConfig(pruning_backend='numpy')):
                score = toytree.infer.sequence_tree_loglikelihood(result['tree'], alignment,
                    model=result['fitted_model'], rate_mixture=result['rate_mixture'])
            np.testing.assert_allclose(score, result['log_likelihood'], atol=1e-6, rtol=1e-10)
            assert result['solver']['verification']['passed']
            row = dict(dataset=case['dataset'], mode=mode, rep=rep, seconds=elapsed,
                       score=score, solver=result['solver'])
            print(case['dataset'], rep, mode, elapsed, score, flush=True)
            if rep >= 0:
                rows.append(row)
                Path(__file__).with_suffix('.json').write_text(json.dumps(rows, indent=2, default=lambda x: x.tolist() if isinstance(x, np.ndarray) else x.item())+'\n')
