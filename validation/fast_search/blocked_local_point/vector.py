"""Four independent sites, preserving scalar state accumulation order."""

from llvmlite import ir
from numba import types
from numba.core import cgutils
from numba.extending import intrinsic
from numba.np.arrayobj import make_array


@intrinsic
def contributions(typingctx, columns, start, decay, rates):
    result = types.UniTuple(types.UniTuple(types.float64, 4), 4)
    signature = result(columns, start, decay, rates)

    def codegen(context, builder, sig, args):
        raw, start, decay, rates = args
        array = make_array(sig.args[0])(context, builder, value=raw)
        vector = ir.VectorType(ir.DoubleType(), 4)
        zero = ir.Constant(vector, [0.0] * 4)
        p = a = b = absolute = zero

        def broadcast(value):
            out = ir.Constant(vector, ir.Undefined)
            out = builder.insert_element(out, value, ir.Constant(ir.IntType(32), 0))
            return builder.shuffle_vector(
                out, out, ir.Constant(ir.VectorType(ir.IntType(32), 4), [0] * 4)
            )

        for state in range(4):
            ptr = cgutils.get_item_pointer(
                context, builder, sig.args[0], array,
                [context.get_constant(types.intp, state), start],
            )
            coeff = builder.load(builder.bitcast(ptr, vector.as_pointer()), align=8)
            value = builder.fmul(coeff, broadcast(builder.extract_value(decay, state)))
            rate = broadcast(builder.extract_value(rates, state))
            first = builder.fmul(value, rate)
            p = builder.fadd(p, value)
            a = builder.fadd(a, first)
            b = builder.fadd(b, builder.fmul(first, rate))
            integers = ir.VectorType(ir.IntType(64), 4)
            magnitude = builder.bitcast(builder.and_(
                builder.bitcast(value, integers),
                ir.Constant(integers, [0x7FFFFFFFFFFFFFFF] * 4),
            ), vector)
            absolute = builder.fadd(absolute, magnitude)
        values = []
        for accum in (p, a, b, absolute):
            values.append(context.make_tuple(builder, sig.return_type.dtype, [
                builder.extract_element(accum, ir.Constant(ir.IntType(32), lane))
                for lane in range(4)
            ]))
        return context.make_tuple(builder, sig.return_type, values)

    return signature, codegen
