"""Check an isolated installed package, optionally blocking acceleration imports."""
import importlib.abc
import json
import runpy
import sys
from pathlib import Path

installed = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(installed))
if '--without-numba' in sys.argv:
    class NoAcceleration(importlib.abc.MetaPathFinder):
        def find_spec(self, fullname, path=None, target=None):
            if fullname.split('.')[0] == 'numba':
                raise ModuleNotFoundError('numba disabled by installation probe')
    sys.meta_path.insert(0, NoAcceleration())
import toytree
assert Path(toytree.__file__).is_relative_to(installed)
runpy.run_path(str(Path(__file__).with_name('api_smoke.py')))
