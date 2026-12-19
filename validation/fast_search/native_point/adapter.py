"""Optional validation-only C prototype; no production dependency or packaging."""

import ctypes
import hashlib
from pathlib import Path
import subprocess

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_coordinate_numba import point as reference

source=Path(__file__).with_name('point.c')
identity=hashlib.sha256(source.read_bytes()).hexdigest()[:16]
library=Path('/tmp')/f'toytree-point-{identity}.so'
if not library.exists():
    subprocess.run(['gcc','-O3','-shared','-fPIC','-std=c99','-fno-fast-math',
                    '-ffp-contract=off','-march=native',str(source),'-lm','-o',str(library)],check=True)
handle=ctypes.CDLL(str(library))
function=handle.evaluate
pd=ctypes.POINTER(ctypes.c_double)
function.argtypes=[ctypes.c_double,ctypes.c_int,ctypes.c_int,ctypes.c_double,
                   pd,pd,pd,pd,pd,ctypes.POINTER(ctypes.c_int64),
                   ctypes.POINTER(ctypes.c_uint8),pd]
function.restype=ctypes.c_int


@njit(cache=False,fastmath=False,error_model='numpy')
def point(length,data):
    """Use native normal-probability arithmetic with reference cancellation fallback."""
    coeff,scales,left,right,rates,weights,eigen,vectors,pi,q,q2,counts,unknown,nsites=data
    output=np.empty(3)
    status=function(length,coeff.shape[0],coeff.shape[1],float(nsites),
                    coeff.ctypes,scales.ctypes,rates.ctypes,weights.ctypes,eigen.ctypes,
                    counts.ctypes,unknown.view(np.uint8).ctypes,output.ctypes)
    if status:
        return reference(length,data)
    return output[0],output[1],output[2]
