"""Paired full searches using conservative versus commuting shared-flank batches."""

import json
import os
from pathlib import Path
import time
import warnings
from unittest.mock import patch

import numpy as np

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src.search._sequence_nni_batch import compatible_proposals

os.sched_setaffinity(0,{2})
case=json.loads(Path('validation/fast_search/inputs/manifest.json').read_text())[0]
tree=toytree.tree(case['start'])
alignment=toytree.io.read_alignment(case['fasta'])
model=toytree.infer.NucleotideModel(case['model'],**case['generating_parameters'])
original=EdgeLikelihoodCache.trial_moves
rows=[]
for rep in range(-1,5):
    for shared in ([False,True] if rep%2 else [True,False]):
        def trial(self,moves,**kwargs):
            return original(self,moves,**{**kwargs,'shared_flanks':shared})
        def select(proposals):
            return compatible_proposals(proposals,shared_flanks=shared)
        with patch.object(EdgeLikelihoodCache,'trial_moves',trial), patch('toytree.infer.src.search._sequence_fast_search.compatible_proposals',select), warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            before=time.perf_counter()
            result=toytree.infer.search_sequence_tree_joint(tree,alignment,model=model,
                fit_parameters=('kappa','base_frequencies'),search_mode='fast',full=True,
                max_evaluations=100000,max_refits=1000,max_cycles=10,max_rounds=30)
            seconds=time.perf_counter()-before
        independent=toytree.infer.sequence_tree_loglikelihood(result['tree'],alignment,model=result['fitted_model'],rate_mixture=result['rate_mixture'])
        np.testing.assert_allclose(independent,result['log_likelihood'],atol=1e-6,rtol=1e-10)
        if rep>=0:
            rows.append(dict(rep=rep,shared=shared,seconds=seconds,score=result['log_likelihood'],
                complete=result['complete'],proposals=result['proposals'],refits=result['full_refits'],
                rf=result['tree'].distance.get_treedist_rf(toytree.tree(case['truth'])),errors=result['errors']))
        print(rep,shared,seconds,result['proposals'],result['log_likelihood'],flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
