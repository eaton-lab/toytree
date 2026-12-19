"""Independent candidate scores and paired timing for retained local scaling."""

import json
import os
from pathlib import Path
import time

import numpy as np

import toytree
from toytree.infer.src.search._sequence_fast_local_numba import refine as original
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration
from .kernel import refine as seed_refine

os.sched_setaffinity(0, {2})
rows=[]
for gamma in (False, True):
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
    seeds = []
    for local in locals_:
        seed = local.start.copy()
        seed_refine(tuple(local.sides), local.logs, np.array(local.order),
                    local.start, 10., incumbent, constants, seed)
        seeds.append(seed)
    for rep in range(-2,5):
        paired = {}
        for name,func in ([('original', original), ('seeded', original)] if rep % 2 else [('seeded', original), ('original', original)]):
            before=time.perf_counter()
            results=[func(tuple(x.sides),x.logs,np.array(x.order), x.start if name == "original" else seeds[i],10.,incumbent,constants) for i,x in enumerate(locals_)]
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
    missed = sum(old[1] > incumbent + 1e-6 and new[1] <= incumbent + 1e-6
                 for old, new in zip(paired['original'], paired['seeded']))
    print("Missed improving proposals", missed, flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
