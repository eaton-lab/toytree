"""Measure larger L-BFGS memory with unchanged objectives and certification."""
import json
import os
import time
from pathlib import Path
from unittest.mock import patch
import numpy as np
import toytree
from toytree.infer.src.likelihood import _sequence_parameters as parameters
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration

os.sched_setaffinity(0, {2})
original = parameters._joint_minimize
cases = json.loads(Path('validation/fast_search/inputs/manifest.json').read_text())
rows = []
for index in (0, 8, 2):
    case = cases[index]
    tree = toytree.tree(case['start'])
    alignment = toytree.io.read_alignment(case['fasta'])
    model = toytree.infer.NucleotideModel(case['model'], **case['generating_parameters'])
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(case['alpha']) if case['alpha'] else None
    for rep in range(-1,3):
        for history in ([10,30,50] if rep % 2 else [50,30,10]):
            def candidate(*args, **kwargs):
                if kwargs['method'] == 'L-BFGS-B':
                    kwargs['options'] = dict(kwargs['options'], maxcor=history)
                return original(*args, **kwargs)
            config = SearchConfig(pruning_backend='numba', nni_backend='numba', branch_backend='coordinate', joint_starts='first_verified')
            with patch.object(parameters,'_joint_minimize',candidate), search_configuration(config):
                before = time.perf_counter()
                result = toytree.infer.fit_sequence_tree(tree,alignment,model=model,rate_mixture=mixture,
                    fit_parameters=('kappa','base_frequencies') if case['model']=='HKY85' else ('exchangeabilities','base_frequencies'),
                    fit_alpha=bool(case['alpha']),full=True)
                seconds=time.perf_counter()-before
            with search_configuration(SearchConfig()):
                independent=toytree.infer.sequence_tree_loglikelihood(result['tree'],alignment,
                    model=result['fitted_model'],rate_mixture=result['rate_mixture'])
            np.testing.assert_allclose(independent,result['log_likelihood'],atol=1e-6,rtol=1e-10)
            row=dict(dataset=case['dataset'],rep=rep,history=history,seconds=seconds,score=result['log_likelihood'],solver=result['solver'])
            if rep>=0:
                rows.append(row)
                Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
            print(case['dataset'],rep,history,round(seconds,4),result['solver'].get('verification',{}).get('passed'),flush=True)
