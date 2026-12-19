"""Compare contraction-only quartet scores and gradients with strict arithmetic."""
import numpy as np
import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src.search._sequence_nni_backend import compiled_transitions
from toytree.infer.src.search._sequence_nni_numba import local as reference
from validation.nni_fma.candidate import local as candidate

checks = 0
for family in ('JC69','K80','F81','HKY85','TN93','GTR'):
    opts = {} if family in ('JC69','K80') else dict(base_frequencies=[.1,.2,.3,.4])
    if family == 'GTR':
        opts['exchangeabilities']=[1,3,2,.7,4,1]
    model=toytree.infer.NucleotideModel(family,**opts)
    for mixture in (None,toytree.infer.SiteRateMixture([0,2],[.5,.5]),toytree.infer.SiteRateMixture.discrete_gamma(.7)):
        tree=toytree.tree('(((a:.1,b:.2):.2,c:.1):.3,d:.1,e:.2);')
        aln=toytree.Alignment.from_string('>a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-\n>e\nACGTCAN-')
        cache=EdgeLikelihoodCache(tree,aln,model,rate_mixture=mixture,backend='numba')
        rates=np.asarray(cache.mixture.rates)
        for prop in cache.neighborhoods():
            for length in (None,0.,1e-12,10.):
                lengths=prop.start if length is None else np.full(5,length)
                matrices=compiled_transitions(model,lengths,rates)
                derivatives=rates[None,:,None,None]*(model._q@matrices)
                for gradient in (False,True):
                    args=(tuple(prop.sides),matrices,derivatives,model._pi,np.array(prop.order),prop.logs,gradient)
                    a,b=reference(*args),candidate(*args)
                    for x,y in zip(a,b):
                        np.testing.assert_array_equal(np.isfinite(x),np.isfinite(y))
                        np.testing.assert_allclose(x,y,atol=1e-12,rtol=1e-12)
                    checks+=1
print(checks,'score/gradient comparisons passed')
