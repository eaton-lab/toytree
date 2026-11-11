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
from toytree.infer.src.likelihood._sequence_pruning_numba import forward, reverse
from .workspace import initialize, original_init
from toytree.infer.src.likelihood._sequence_pruning_backend import PruningWorkspace
from toytree.infer.src.likelihood._sequence_pruning_numba import forward as original
from unittest.mock import patch

os.sched_setaffinity(0, {2})
cases = json.loads(Path('validation/fast_search/inputs/manifest.json').read_text())
rows = []
for idx in (0, 4, 8, 2, 6):
    case = cases[idx]
    tree = toytree.tree(case['start'])
    alignment = toytree.io.read_alignment(case['fasta'])
    model = toytree.infer.NucleotideModel(case['model'], **case['generating_parameters'])
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(case['alpha']) if case['alpha'] else None
    contexts = {}
    for mode in ('original', 'persistent'):
        with patch.object(PruningWorkspace, '__init__', initialize if mode == 'persistent' else original_init):
            with search_configuration(SearchConfig(pruning_backend='numba')):
                contexts[mode] = _SequencePruning(tree, alignment, model, 'likelihood', mixture)
    with search_configuration(SearchConfig()):
        reference = _SequencePruning(tree, alignment, model, 'likelihood', mixture)
    coordinates = ModelCoordinates(model, ('base_frequencies',), (.001, 1000), 1e-6)
    lengths = np.array([n.dist for n in tree])
    for gradient in (False, True):
        options = dict(gradient=gradient, model_derivatives=coordinates.derivatives(coordinates.starts) if gradient else None)
        expected = reference.evaluate(lengths, **options)
        for rep in range(-1,3):
            modes = ['original','persistent'] if rep % 2 else ['persistent','original']
            for mode in modes:
                context = contexts[mode]
                begin = time.perf_counter()
                for _ in range(3):
                    actual = context.evaluate(lengths, **options)
                elapsed = (time.perf_counter()-begin)/3
                for a,b in zip(actual,expected):
                    if b is not None:
                        np.testing.assert_allclose(a,b,atol=1e-8,rtol=1e-10)
                if gradient:
                    np.testing.assert_allclose(context.model_scores,reference.model_scores,atol=1e-8,rtol=1e-10)
                if rep >= 0:
                    rows.append(dict(dataset=case['dataset'],gradient=gradient,rep=rep,mode=mode,seconds=elapsed))
                print(case['dataset'],gradient,rep,mode,round(elapsed,5),flush=True)
        Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
