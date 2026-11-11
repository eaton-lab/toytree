"""Measure complete pruning evaluations; independently check sites and gradients."""
import json
import os
import time
from pathlib import Path

import numpy as np
import toytree
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration
from validation.inference_cleanup.import_snapshot import load_snapshot
forward = load_snapshot('validation.fast_search.partial_restart.reference').forward
reverse = load_snapshot('validation.fast_search.partial_restart.reference').reverse
from .kernel import forward as partial_restart
from ..sensitivity_scores.kernel import reverse as sensitivity

os.sched_setaffinity(0, {2})
cases = json.loads(Path('validation/fast_search/inputs/manifest.json').read_text())
rows = []
for idx in (0, 4, 2):
    case = cases[idx]
    tree = toytree.tree(case['start'])
    alignment = toytree.io.read_alignment(case['fasta'])
    model = toytree.infer.NucleotideModel(case['model'], **case['generating_parameters'])
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(case['alpha']) if case['alpha'] else None
    with search_configuration(SearchConfig(pruning_backend='numba')):
        context = _SequencePruning(tree, alignment, model, 'likelihood', mixture)
    with search_configuration(SearchConfig()):
        reference = _SequencePruning(tree, alignment, model, 'likelihood', mixture)
    coordinates = ModelCoordinates(model, ('base_frequencies',), (.001, 1000), 1e-6)
    lengths = np.array([n.dist for n in tree])
    for gradient in (False, True):
        options = dict(gradient=gradient, model_derivatives=coordinates.derivatives(coordinates.starts) if gradient else None)
        expected = reference.evaluate(lengths, **options)
        for rep in range(-2,5):
            modes = ['original','partial_restart'] if rep % 2 else ['partial_restart','original']
            for mode in modes:
                context._workspace.forward = partial_restart if mode == 'partial_restart' else forward
                context._workspace.reverse = sensitivity if mode == 'sensitivity' else reverse
                begin = time.perf_counter()
                for _ in range(10):
                    actual = context.evaluate(lengths, **options)
                elapsed = (time.perf_counter()-begin)/10
                for a,b in zip(actual,expected):
                    if b is not None:
                        np.testing.assert_allclose(a,b,atol=1e-8,rtol=1e-10)
                if gradient:
                    np.testing.assert_allclose(context.model_scores,reference.model_scores,atol=1e-8,rtol=1e-10)
                if rep >= 0:
                    rows.append(dict(dataset=case['dataset'],gradient=gradient,rep=rep,mode=mode,seconds=elapsed))
                print(case['dataset'],gradient,rep,mode,round(elapsed,5),flush=True)
        Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
