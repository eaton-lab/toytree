"""Indexed directional messages and complete serial coordinate sweeps."""

import numpy as np
from numba import njit

from toytree.infer.src.likelihood._sequence_coordinate_numba import (
    accumulate_message,
    optimize,
    prepare_edge,
)
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False, error_model="numpy")
def ensure(target, state, constants):
    """Rebuild dependencies iteratively, preserving neighbor multiplication order."""
    (
        deps,
        degree,
        downstream,
        ndown,
        origins,
        leaves,
        values,
        scales,
        valid,
        matrices,
        mvalid,
        lengths,
        stack,
    ) = state
    rates, weights, eigen, vectors, pi, q, q2, counts, unknown, nsites = constants
    top = 1
    stack[0] = target
    while top:
        top -= 1
        token = stack[top]
        ready = token < 0
        node = -token - 1 if ready else token
        if valid[node]:
            continue
        if not ready:
            stack[top] = -node - 1
            top += 1
            for pos in range(degree[node]):
                dep = deps[node, pos]
                if not valid[dep]:
                    stack[top] = dep
                    top += 1
            continue
        if origins[node] < len(leaves):
            for cat in range(len(rates)):
                values[node, cat] = leaves[origins[node]]
        else:
            values[node].fill(1.0)
        scales[node].fill(0.0)
        for pos in range(degree[node]):
            dep = deps[node, pos]
            edge = dep // 2
            if not mvalid[edge]:
                transition, status = checked_transitions(
                    np.array([lengths[edge]]), rates, eigen, vectors, pi
                )
                if status:
                    return status
                matrices[edge] = transition[0]
                mvalid[edge] = True
            accumulate_message(
                values[node], scales[node], values[dep], scales[dep], matrices[edge]
            )
        valid[node] = True
    return 0


@njit(cache=True, fastmath=False, error_model="numpy")
def change(edge, length, state):
    """Invalidate exactly the messages depending on an altered incoming edge."""
    (
        deps,
        degree,
        downstream,
        ndown,
        origins,
        leaves,
        values,
        scales,
        valid,
        matrices,
        mvalid,
        lengths,
        stack,
    ) = state
    if lengths[edge] == length:
        return
    lengths[edge] = length
    mvalid[edge] = False
    top = 0
    for direction in (2 * edge, 2 * edge + 1):
        for pos in range(ndown[direction]):
            stack[top] = downstream[direction, pos]
            top += 1
    while top:
        top -= 1
        node = stack[top]
        if not valid[node]:
            continue
        valid[node] = False
        for pos in range(ndown[node]):
            stack[top] = downstream[node, pos]
            top += 1


@njit(cache=True, fastmath=False, error_model="numpy")
def sweep(order, upper, state, constants):
    """Optimize each edge once; public full-pruning convergence remains separate."""
    (
        deps,
        degree,
        downstream,
        ndown,
        origins,
        leaves,
        values,
        scales,
        valid,
        matrices,
        mvalid,
        lengths,
        stack,
    ) = state
    rates, weights, eigen, vectors, pi, q, q2, counts, unknown, nsites = constants
    sqrt_pi = np.sqrt(pi)
    evaluations = 0
    for edge in order:
        left, right = 2 * edge, 2 * edge + 1
        status = ensure(left, state, constants)
        if status:
            return evaluations, status
        status = ensure(right, state, constants)
        if status:
            return evaluations, status
        coeff, logs = prepare_edge(
            values[left], values[right], scales[left], scales[right], sqrt_pi, vectors
        )
        data = (
            coeff,
            logs,
            values[left],
            values[right],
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
        )
        length, count = optimize(lengths[edge], upper, data)
        evaluations += count
        change(edge, length, state)
    return evaluations, 0
