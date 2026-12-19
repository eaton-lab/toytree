"""Measure cache construction and unchanged verification separately, serially."""
import json
import os
import time
from pathlib import Path

import numpy as np
import toytree
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration
from toytree.infer.src._shared._sequence_verification import adaptive_derivative
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from validation.fast_search.compiled_edge_cache.cache import CompiledCache
from .probe import run

os.sched_setaffinity(0,{2})
manifest=json.loads(Path('validation/fast_search/inputs/manifest.json').read_text())
rows=[]
for index in (0,4,2):
    case=manifest[index]
    tree=toytree.tree(case['start'])
    alignment=toytree.io.read_alignment(case['fasta'])
    model=toytree.infer.NucleotideModel(case['model'],**case['generating_parameters'])
    mixture=toytree.infer.SiteRateMixture.discrete_gamma(case['alpha']) if case['alpha'] else None
    with search_configuration(SearchConfig(pruning_backend='numba')):
        context=_SequencePruning(tree,alignment,model,'likelihood',mixture)
    lengths=np.array([node.dist for node in tree])
    groups=[(i,[i]) for i in range(tree.nnodes-1)]
    baseline=-float(context.counts@context.evaluate(lengths)[0])/context.nsites
    bounds=[(0.,10.)]*len(groups)
    oracle=FixedEdgeLikelihood(context,lengths,groups)
    for rep in range(-1,5):
        for mode in (['original','compiled'] if rep%2 else ['compiled','original']):
            cls=FixedEdgeLikelihood if mode=='original' else CompiledCache
            begin=time.perf_counter()
            cache=cls(context,lengths,groups)
            elapsed=time.perf_counter()-begin
            for i in (0,len(groups)//2,len(groups)-1):
                np.testing.assert_allclose(cache.objective(i,lengths[i]),oracle.objective(i,lengths[i]),atol=1e-10,rtol=1e-12)
            if rep>=0:rows.append(dict(dataset=case['dataset'],phase='cache',mode=mode,rep=rep,seconds=elapsed))
            print(case['dataset'],'cache',rep,mode,elapsed,flush=True)
            cache=None
    expected=None
    for rep in range(-1,5):
        for mode in (['original','compiled'] if rep%2 else ['compiled','original']):
            begin=time.perf_counter()
            if mode=='original':
                reports=[adaptive_derivative(lambda x,jac=False: oracle.objective(i,x[i]),lengths[:-1],i,bounds,1e-5,baseline) for i in range(len(groups))]
            else:
                reports=[run(oracle,i,lengths[i],bounds[i],1e-5,baseline) for i in range(len(groups))]
            elapsed=time.perf_counter()-begin
            if expected is None:expected=reports
            for a,b in zip(reports,expected):
                for key in a:
                    if isinstance(a[key],str):assert a[key]==b[key]
                    else:np.testing.assert_equal(a[key],b[key],err_msg=key)
            if rep>=0:rows.append(dict(dataset=case['dataset'],phase='derivative',mode=mode,rep=rep,seconds=elapsed,evaluations=sum(x['evaluations'] for x in reports)))
            print(case['dataset'],'derivative',rep,mode,elapsed,flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
