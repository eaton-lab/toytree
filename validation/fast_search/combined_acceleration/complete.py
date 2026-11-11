"""Paired complete searches; no other timing or test workloads may overlap.

Same-process timing isolates warm runtime. Peak-memory and phangorn comparisons
remain separate fresh-process measurements; do not combine their absolute times.
"""
import json
import os
import time
import warnings
from pathlib import Path
from unittest.mock import patch

import numpy as np
import toytree
kernel = toytree.infer
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration
from toytree.infer.src.likelihood import _sequence_parameters as parameters
from toytree.infer.src.search import _sequence_fast_local_numba as local_kernel
from toytree.infer.src.likelihood._sequence_pruning_backend import PruningWorkspace
from validation.fast_search.guarded_factors.refine import refine as guarded_refine
from validation.fast_search.bounded_reverse.kernel import reverse as adaptive_reverse
original_refine = local_kernel.refine
original_init = PruningWorkspace.__init__
def candidate_init(self, context, forward, reverse):
    original_init(self, context, forward, adaptive_reverse)
original = parameters._joint_minimize

def candidate(*args, **kwargs):
    if kwargs['method'] == 'L-BFGS-B':
        kwargs['options'] = dict(kwargs['options'], maxcor=30)
    return original(*args, **kwargs)

os.sched_setaffinity(0, {2})
cases = json.loads(Path('validation/fast_search/inputs/manifest.json').read_text())
rows = []
for index in (0, 8, 2, 5):
    case = cases[index]
    tree = toytree.tree(case['start'])
    truth = toytree.tree(case['truth'])
    alignment = toytree.io.read_alignment(case['fasta'])
    model = toytree.infer.NucleotideModel(case['model'], **case['generating_parameters'])
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(case['alpha']) if case['alpha'] else None
    for rep in range(-1, 3):
        for mode in (['original','candidate'] if rep % 2 else ['candidate','original']):
            with patch.object(parameters, '_joint_minimize', original if mode == 'original' else candidate), patch.object(local_kernel, 'refine', original_refine if mode == 'original' else guarded_refine), patch.object(PruningWorkspace, '__init__', original_init if mode == 'original' else candidate_init), warnings.catch_warnings(record=True) as caught:
                before = time.perf_counter()
                result = toytree.infer.search_sequence_tree_joint(
                    tree, alignment, model=model, rate_mixture=mixture,
                    fit_parameters=('kappa','base_frequencies') if case['model']=='HKY85' else ('exchangeabilities','base_frequencies'),
                    fit_alpha=bool(case['alpha']), search_mode='fast', full=True,
                    max_evaluations=100000, max_refits=1000, max_rounds=30, max_cycles=10,
                )
                seconds = time.perf_counter()-before
            with search_configuration(SearchConfig()):
                independent = toytree.infer.sequence_tree_loglikelihood(result['tree'],alignment,
                    model=result['fitted_model'],rate_mixture=result['rate_mixture'])
            np.testing.assert_allclose(independent,result['log_likelihood'],atol=1e-6,rtol=1e-10)
            record = dict(dataset=case['dataset'],rep=rep,mode=mode,seconds=seconds,
                score=result['log_likelihood'],independent_score=independent,tree=result['tree'].write(),
                complete=result['complete'],stop=result['stop_reason'],errors=result['errors'],
                rf=result['tree'].distance.get_treedist_rf(truth),proposals=result['proposals'],
                refits=result['full_refits'],warnings=[str(x.message) for x in caught])
            if rep>=0:
                rows.append(record)
                Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
            print(case['dataset'], rep, mode, round(seconds,3), record['complete'],record['rf'],flush=True)
