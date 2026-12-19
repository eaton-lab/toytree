"""Portable four-eigenvector projections with scalar-equivalent operation order."""
from llvmlite import ir
from numba import types
from numba.core import cgutils
from numba.extending import intrinsic
from numba.np.arrayobj import make_array


@intrinsic
def project(typingctx, left, right, coeff, cat, site, roots, rows):
    for array in (left, right, coeff):
        if not isinstance(array, types.Array) or array.dtype != types.float64 or array.layout != 'C':
            return None
    signature = types.void(left, right, coeff, cat, site, roots, rows)

    def codegen(context, builder, sig, args):
        left, right, coeff, cat, site, roots, rows = args
        zero = context.get_constant(types.intp, 0)
        vt = ir.VectorType(ir.DoubleType(), 4)
        it = ir.IntType(32)
        def pointer(value, typ):
            ary = make_array(typ)(context, builder, value=value)
            return builder.bitcast(cgutils.get_item_pointer(context, builder, typ, ary, [cat, site, zero]), vt.as_pointer())
        rootv = ir.Constant(vt, ir.Undefined)
        for i in range(4):
            rootv = builder.insert_element(rootv, builder.extract_value(roots, i), ir.Constant(it,i))
        lv = builder.fmul(builder.load(pointer(left,sig.args[0]),align=8),rootv)
        rv = builder.fmul(builder.load(pointer(right,sig.args[1]),align=8),rootv)
        a = b = ir.Constant(vt, [0.0]*4)
        for state in range(4):
            row = ir.Constant(vt, ir.Undefined)
            for eigen in range(4):
                row = builder.insert_element(row,builder.extract_value(rows,state*4+eigen),ir.Constant(it,eigen))
            mask=ir.Constant(ir.VectorType(it,4),[state]*4)
            a=builder.fadd(a,builder.fmul(builder.shuffle_vector(lv,lv,mask),row))
            b=builder.fadd(b,builder.fmul(builder.shuffle_vector(rv,rv,mask),row))
        builder.store(builder.fmul(a,b),pointer(coeff,sig.args[2]),align=8)
        return context.get_dummy_value()
    return signature, codegen
