"""Portable LLVM four-state vectors, without relaxed arithmetic."""

from llvmlite import ir
from numba import types
from numba.core import cgutils
from numba.extending import intrinsic
from numba.np.arrayobj import make_array


@intrinsic
def update(typingctx, partials, contributions, parent, child, site, save, columns):
    for array in (partials, contributions):
        if (
            not isinstance(array, types.Array)
            or array.dtype != types.float64
            or array.ndim != 3
            or not array.mutable
        ):
            return None
    result = types.UniTuple(types.float64, 4)
    signature = result(partials, contributions, parent, child, site, save, columns)

    def codegen(context, builder, sig, args):
        p, c, parent, child, site, save, columns = args
        p = make_array(sig.args[0])(context, builder, value=p)
        c = make_array(sig.args[1])(context, builder, value=c)
        zero = context.get_constant(types.intp, 0)
        vector_type = ir.VectorType(ir.DoubleType(), 4)

        def pointer(array, typ, node):
            addr = cgutils.get_item_pointer(
                context, builder, typ, array, [node, site, zero]
            )
            return builder.bitcast(addr, vector_type.as_pointer())

        child_ptr = pointer(p, sig.args[0], child)
        values = builder.load(child_ptr, align=8)
        accum = ir.Constant(vector_type, [0.0] * 4)
        for other in range(4):
            column = ir.Constant(vector_type, ir.Undefined)
            for state in range(4):
                column = builder.insert_element(
                    column,
                    builder.extract_value(columns, other * 4 + state),
                    ir.Constant(ir.IntType(32), state),
                )
            mask = ir.Constant(ir.VectorType(ir.IntType(32), 4), [other] * 4)
            broadcast = builder.shuffle_vector(values, values, mask)
            accum = builder.fadd(accum, builder.fmul(broadcast, column))
        with builder.if_then(save):
            builder.store(accum, pointer(c, sig.args[1], child), align=8)
        parent_ptr = pointer(p, sig.args[0], parent)
        updated = builder.fmul(builder.load(parent_ptr, align=8), accum)
        builder.store(updated, parent_ptr, align=8)
        return context.make_tuple(
            builder,
            sig.return_type,
            [
                builder.extract_element(updated, ir.Constant(ir.IntType(32), i))
                for i in range(4)
            ],
        )

    return signature, codegen
