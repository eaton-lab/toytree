"""Fresh-process whole-search check of two bounded reuse optimizations."""
import json
import runpy
import sys
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from validation.fast_search.blocked_vector.kernel import evaluate
from validation.fast_search.positive_mixture_probe.cache import PreparedEdgeLikelihood

index, mode, target = sys.argv[1:]
sys.argv = ['validation.fast_search.complete_worker', index, 'fast', target]
with ExitStack() as stack:
    if mode == 'candidate':
        stack.enter_context(patch.object(_SequencePruning, 'evaluate', evaluate))
        stack.enter_context(patch.object(FixedEdgeLikelihood, 'objective', PreparedEdgeLikelihood.objective))
    elif mode != 'original':
        raise ValueError(mode)
    runpy.run_module('validation.fast_search.complete_worker', run_name='__main__')
path=Path(target)
record=json.loads(path.read_text())
record['experiment_mode']=mode
path.write_text(json.dumps(record,indent=2)+'\n')
