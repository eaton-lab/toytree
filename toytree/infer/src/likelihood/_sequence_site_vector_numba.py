"""Four independent sites, preserving scalar state accumulation order."""

import numpy as np
from llvmlite import ir
from numba import njit, types
from numba.core import cgutils
from numba.extending import intrinsic
from numba.np.arrayobj import make_array

from toytree.infer.src.likelihood._sequence_coordinate_numba import (
    point as reference_point,
)


@intrinsic
def contributions(typingctx, columns, start, decay, rates):
    if (
        not isinstance(columns, types.Array)
        or columns.dtype != types.float64
        or columns.ndim != 2
        or columns.layout != "C"
        or decay != types.UniTuple(types.float64, 4)
        or rates != types.UniTuple(types.float64, 4)
    ):
        return None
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
                context,
                builder,
                sig.args[0],
                array,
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
            magnitude = builder.bitcast(
                builder.and_(
                    builder.bitcast(value, integers),
                    ir.Constant(integers, [0x7FFFFFFFFFFFFFFF] * 4),
                ),
                vector,
            )
            absolute = builder.fadd(absolute, magnitude)
        values = []
        for accum in (p, a, b, absolute):
            values.append(
                context.make_tuple(
                    builder,
                    sig.return_type.dtype,
                    [
                        builder.extract_element(
                            accum, ir.Constant(ir.IntType(32), lane)
                        )
                        for lane in range(4)
                    ],
                )
            )
        return context.make_tuple(builder, sig.return_type, values)

    return signature, codegen


@njit(cache=True, fastmath=False, error_model="numpy")
def constant_point(length, prepared):
    """Vectorize four sites at a time, retaining ordered scalar totals.

    Columns must be a contiguous copy of the single category coefficient matrix
    transposed to state-by-site order. Tail sites and cancellation fallback use
    the original scalar operations. No site or state reduction is reassociated.
    """
    data, columns = prepared
    (
        coeff,
        scales,
        left,
        right,
        rates,
        weights,
        eigen,
        vectors,
        pi,
        q,
        q2,
        counts,
        unknown,
        nsites,
    ) = data
    decays = np.exp(length * rates[:, None] * eigen[None, :])
    decay = tuple((decays[0, 0], decays[0, 1], decays[0, 2], decays[0, 3]))
    r = tuple(
        (
            rates[0] * eigen[0],
            rates[0] * eigen[1],
            rates[0] * eigen[2],
            rates[0] * eigen[3],
        )
    )
    logweight = np.log(weights[0])
    total = grad = hess = 0.0
    n = coeff.shape[1]
    stop = n // 4 * 4
    for start in range(0, stop, 4):
        ps, firsts, seconds, absolutes = contributions(columns, start, decay, r)
        for lane in range(4):
            site = start + lane
            if unknown[site]:
                continue
            p, a, b, absolute = ps[lane], firsts[lane], seconds[lane], absolutes[lane]
            if p <= 1e-8 * absolute:
                return reference_point(length, data)
            logp = scales[0, site] + np.log(p) + logweight
            if not np.isfinite(logp):
                return np.inf, np.nan, np.nan
            first = a / p if p > 0 else 0.0
            second = b / p if p > 0 else 0.0
            total += counts[site] * logp
            grad += counts[site] * first
            hess += counts[site] * (second - first * first)
    for site in range(stop, n):
        if unknown[site]:
            continue
        p = a = b = absolute = 0.0
        for state in range(4):
            value = coeff[0, site, state] * decays[0, state]
            rate = rates[0] * eigen[state]
            p += value
            a += value * rate
            b += value * rate * rate
            absolute += abs(value)
        if p <= 1e-8 * absolute:
            return reference_point(length, data)
        logp = scales[0, site] + np.log(p) + logweight
        if not np.isfinite(logp):
            return np.inf, np.nan, np.nan
        first = a / p if p > 0 else 0.0
        second = b / p if p > 0 else 0.0
        total += counts[site] * logp
        grad += counts[site] * first
        hess += counts[site] * (second - first * first)
    return -total / nsites, -grad / nsites, -hess / nsites
