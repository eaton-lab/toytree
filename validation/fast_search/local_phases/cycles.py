"""Development-only x86 cycle counter for relative compiled-kernel phase costs."""
from llvmlite import ir
from numba import types
from numba.core import cgutils
from numba.extending import intrinsic


@intrinsic
def cycles(typingctx):
    signature = types.uint64()
    def codegen(context, builder, sig, args):
        function = cgutils.get_or_insert_function(builder.module,
            ir.FunctionType(ir.IntType(64), []), 'llvm.readcyclecounter')
        return builder.call(function, [])
    return signature, codegen
