"""Check shared optimizer code against the measured standalone prototype."""

import json
import os
from pathlib import Path
import time

import numpy as np

import toytree
from toytree.infer.src.search._sequence_fast_local_numba import refine as original
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration
from .kernel import refine as measured
phase_counts = np.zeros(3, dtype=np.uint64)
def retained(*args):
    return measured(*args, phase_counts)

os.sched_setaffinity(0, {2})
rows=[]
for gamma in (False, True):
    phase_counts[:] = 0
    tree=toytree.rtree.unittree(100,seed=19).unroot()
    for node in tree[:-1]:
        node._dist *= .2
    model=toytree.infer.NucleotideModel('HKY85',kappa=3,base_frequencies=[.3,.2,.2,.3])
    mix=toytree.infer.SiteRateMixture.discrete_gamma(.7) if gamma else None
    aln=tree.pcm.simulate_sequence_alignment(1000, model=model, rate_mixture=mix,seed=19)
    with search_configuration(SearchConfig(nni_backend='numba')):
        cache=EdgeLikelihoodCache(tree,aln,model,rate_mixture=mix)
    locals_=list(cache.neighborhoods())
    incumbent=float(cache.edge_loglikelihood(locals_[0].u,locals_[0].v)@cache.counts)
    constants=(np.asarray(cache.mixture.rates),np.asarray(cache.mixture.weights),model._eigenvalues,
               model._eigenvectors,model._pi,model._q,model._q@model._q,cache.counts,cache.unknown,cache.nsites)
    for rep in range(-1,2):
        paired = {}
        for name,func in ([('production',original),('prototype',retained)] if rep%2 else [('prototype',retained),('production',original)]):
            before=time.perf_counter()
            results=[func(tuple(x.sides),x.logs,np.array(x.order),x.start,10.,incumbent,constants) for x in locals_]
            elapsed=time.perf_counter()-before
            paired[name] = results
            for local,result in zip(locals_,results):
                lengths,score,_,status,_=result
                assert not status
                expected=local.evaluate(lengths,False)[0]
                np.testing.assert_allclose(score,expected,atol=1e-7,rtol=0)
            if rep>=0:
                rows.append(dict(gamma=gamma,rep=rep,mode=name,seconds=elapsed,
                                 scores=[float(x[1]) for x in results],
                                 evaluations=sum(int(x[2]) for x in results)))
            print(gamma,rep,name,elapsed,flush=True)
    print("counters", gamma, phase_counts.tolist(), flush=True)
    missed = sum(old[1] > incumbent + 1e-6 and new[1] <= incumbent + 1e-6
                 for old, new in zip(paired['production'], paired['prototype']))
    assert missed == 0
Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')

print("phase cycles:",phase_counts.tolist())
Path(__file__).with_name("cycles.json").write_text(json.dumps(phase_counts.tolist()))
