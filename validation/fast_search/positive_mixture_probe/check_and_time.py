"""Alternate ordered positive-state verification probes over all edges."""
import json
import os
import time
from pathlib import Path
from types import MethodType
import numpy as np
import toytree
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from .cache import PreparedEdgeLikelihood

os.sched_setaffinity(0, {2})
cases = json.loads(Path('validation/fast_search/inputs/manifest.json').read_text())
rows=[]
for index in (0,8,11):
    case=cases[index]
    record=json.loads((Path('validation/fast_search/complete_guarded_history')/(case['dataset']+'-fast-0.json')).read_text())
    tree=toytree.tree(record['tree'])
    alignment=toytree.io.read_alignment(case['fasta'])
    model=toytree.infer.NucleotideModel('GTR',base_frequencies=record['frequencies'],exchangeabilities=record['exchangeabilities'])
    mixture=toytree.infer.SiteRateMixture.discrete_gamma(record['alpha']) if record['alpha'] else None
    with search_configuration(SearchConfig(pruning_backend='numba')):
        context=_SequencePruning(tree,alignment,model,'likelihood',mixture)
    lengths=np.array([n.dist for n in tree])
    cache=FixedEdgeLikelihood(context,lengths,[(i,[i]) for i in range(tree.nnodes-1)])
    methods={'original':cache.objective,'vector':MethodType(PreparedEdgeLikelihood.objective,cache)}
    probes=[(i,max(0.0,lengths[i]+d)) for i in range(tree.nnodes-1) for d in (-1e-6,0,1e-6)]
    for rep in range(-1,3):
        values={}
        for name in (['original','vector'] if rep%2 else ['vector','original']):
            before=context.evaluations
            start=time.perf_counter()
            values[name]=np.array([methods[name](i,length) for i,length in probes])
            elapsed=time.perf_counter()-start
            assert context.evaluations-before==len(probes)*len(context.rate_mixture.rates)
            if rep>=0:
                rows.append(dict(dataset=case['dataset'],rep=rep,mode=name,seconds=elapsed,probes=len(probes)))
            print(case['dataset'],rep,name,elapsed,flush=True)
        np.testing.assert_allclose(values['original'],values['vector'],atol=1e-10,rtol=1e-12)
    Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
