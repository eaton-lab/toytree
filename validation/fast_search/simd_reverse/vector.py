"""Portable four-output dot product, preserving each scalar addition order."""
from llvmlite import ir
from numba import types
from numba.extending import intrinsic


@intrinsic
def dot4(typingctx, values, rows):
    signature = types.UniTuple(types.float64, 4)(values, rows)
    def codegen(context, builder, sig, args):
        values, rows = args
        vt = ir.VectorType(ir.DoubleType(), 4)
        it = ir.IntType(32)
        result = ir.Constant(vt, [0.0] * 4)
        for other in range(4):
            scalar = builder.extract_value(values, other)
            broadcast = ir.Constant(vt, ir.Undefined)
            row = ir.Constant(vt, ir.Undefined)
            for state in range(4):
                index = ir.Constant(it, state)
                broadcast = builder.insert_element(broadcast, scalar, index)
                row = builder.insert_element(row, builder.extract_value(rows, other * 4 + state), index)
            result = builder.fadd(result, builder.fmul(broadcast, row))
        return context.make_tuple(builder, sig.return_type, [builder.extract_element(result, ir.Constant(it, i)) for i in range(4)])
    return signature, codegen
