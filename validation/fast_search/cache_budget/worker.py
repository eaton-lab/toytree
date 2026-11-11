"""Fresh-process runtime and peak-memory control for the category-cache budget."""
import json
import runpy
import sys
from pathlib import Path
from toytree.infer.src.likelihood import sequence_tree

index, mode, target = sys.argv[1:]
budget = {'small': 32, 'large': 512}[mode] * 1024**2
sequence_tree._FORWARD_CACHE_BYTES = budget
sys.argv = ['validation.fast_search.complete_worker', index, 'fast', target]
runpy.run_module('validation.fast_search.complete_worker', run_name='__main__')
path = Path(target)
record = json.loads(path.read_text())
record['cache_budget_bytes'] = budget
path.write_text(json.dumps(record, indent=2)+'\n')
