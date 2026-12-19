"""Private, optional Pyro execution for model-independent unconstrained targets.

Importing this module does not import torch or Pyro. Model adapters own their
scientific density, transforms (including Jacobians), initialization and derived
quantities. This runner owns only execution, random streams and diagnostics.
"""

import time
from dataclasses import dataclass, field
from numbers import Integral
from typing import Callable

import numpy as np
import pandas as pd

from toytree.pcm.src._shared._mcmc_diagnostics import chain_diagnostics
from toytree.pcm.src._shared.validation import (
    get_rng,
    validate_finite_float,
    validate_positive_int,
)
from toytree.utils import ToytreeError

VERSION = "private-pyro-nuts-v1"


def optional_pyro():
    """Load optional dependencies only on use, with an actionable error."""
    try:
        import pyro
        import torch
    except ImportError as exc:
        raise ImportError(
            "The Pyro NUTS backend requires optional pyro-ppl and PyTorch. "
            "Install them in a separate environment; ordinary ToyTree methods "
            "do not require either package."
        ) from exc
    return pyro, torch


@dataclass(frozen=True)
class NUTSTarget:
    """Contract between any scientific model adapter and the optional runner.

    potential_fn maps a dictionary of CPU float64 tensors to a scalar CPU
    float64 tensor containing negative log density in unconstrained coordinates.
    It must be deterministic and differentiable, and include every
    change-of-variable Jacobian. shapes declares each coordinate
    block's shape (empty tuple means scalar). initialize receives an independent
    NumPy Generator and returns finite NumPy values with exactly those shapes.
    metadata is copied into the result for provenance; it cannot alter sampling.
    No tree, threshold, likelihood family or Pyro sample-site convention is
    required. An empty shapes mapping describes a deterministic target.
    """

    potential_fn: Callable
    initialize: Callable
    shapes: dict
    metadata: dict = field(default_factory=dict)


@dataclass
class NUTSResult:
    """Generic unconstrained draws and execution evidence, without model summaries.

    Each draws array has shape (chain, retained draw, *coordinate shape).
    Incomplete chains retain their finite prefixes and NaN suffixes; the pooled
    diagnostic table is withheld. complete describes execution, while converged
    additionally requires no divergences, R-hat <= 1.01 and bulk/tail ESS >= 400
    for every unconstrained scalar. Adapters must also assess derived quantities.
    """

    complete: bool
    converged: bool
    draws: dict = field(repr=False)
    diagnostics: pd.DataFrame = field(repr=False)
    chains: pd.DataFrame = field(repr=False)
    chain_seeds: tuple = field(repr=False)
    settings: dict = field(repr=False)
    seconds: float


def summarize_coordinates(draws):
    """Diagnose each scalar separately, retaining its named block and index."""
    rows = []
    for name, values in draws.items():
        for index in np.ndindex(values.shape[2:]):
            x = values[(slice(None), slice(None)) + index]
            rows.append(dict(block=name, index=index, **chain_diagnostics(x)))
    return pd.DataFrame(rows)


def sample_nuts(
    target,
    *,
    num_chains=4,
    num_samples=1000,
    warmup_steps=500,
    seed=None,
    target_accept_prob=0.9,
    max_tree_depth=8,
    full_mass=False,
    max_seconds=None,
    max_draw_memory_mb=256.0,
):
    """Run sequential independent CPU/float64 NUTS chains on a private target.

    Parameters
    ----------
    target : NUTSTarget
        Model-independent density/initialization contract described above.
    num_chains, num_samples, warmup_steps : int
        At least two chains and twenty retained draws per chain. num_samples
        excludes warmup; warmup_steps is nonnegative. No thinning is applied.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Simulation RNG contract. Generator inputs advance in place to generate
        separate uint64 chain seeds. The caller's global torch RNG is restored.
        Reproducibility is within a fixed numerical/software environment.
    target_accept_prob : float
        Warmup target in (0, 1); adaptation freezes after warmup.
    max_tree_depth : int
        Maximum NUTS doubling depth, restricted to 1..15 in this prototype.
    full_mass : bool
        Adapt a dense mass matrix if True; default diagonal uses less memory.
    max_seconds : float, optional
        Positive cooperative limit per chain, including setup and warmup.
        Checked inside potential evaluations and between transitions. One
        tensor operation can overrun the limit. Stops retain partial draws.
    max_draw_memory_mb : float
        Positive limit for retained NumPy arrays in MiB. Does not bound the
        torch runtime, autodiff graph, adapter outputs or dense mass matrix.

    Returns
    -------
    NUTSResult
        Named unconstrained draws; rank-normalized diagnostics; chain timing,
        transition acceptance, divergences and potential evaluation counts;
        seeds and dependency versions. A failed chain is never retried or
        silently dropped. No likelihood/AIC or model-specific interpretation
        is inferred. Native Pyro acceptance is the fraction of transitions
        that select a proposal, not its warmup acceptance-probability target.

    Notes
    -----
    The low-level Pyro kernel permits bounded execution and retained prefixes
    without an additional copy of all samples. NUTS trajectories remain Pyro's
    implementation. Run separate fit tasks in separate processes; torch's CPU
    RNG is global, so this runner is not safe for concurrent threads.
    """
    if not isinstance(target, NUTSTarget):
        raise TypeError("target must be a NUTSTarget.")
    num_chains = validate_positive_int(num_chains, "num_chains")
    num_samples = validate_positive_int(num_samples, "num_samples")
    depth = validate_positive_int(max_tree_depth, "max_tree_depth")
    if num_chains < 2 or num_samples < 20:
        raise ToytreeError("Require at least two chains and twenty retained draws.")
    if (
        isinstance(warmup_steps, (bool, np.bool_))
        or not isinstance(warmup_steps, Integral)
        or warmup_steps < 0
    ):
        raise ToytreeError("warmup_steps must be a nonnegative integer.")
    if depth > 15:
        raise ToytreeError("max_tree_depth must be at most 15 in this prototype.")
    if not isinstance(full_mass, (bool, np.bool_)):
        raise ToytreeError("full_mass must be boolean.")
    accept = validate_finite_float(target_accept_prob, "target_accept_prob")
    memory = validate_finite_float(max_draw_memory_mb, "max_draw_memory_mb")
    if not 0 < accept < 1 or memory <= 0:
        raise ToytreeError("Require 0 < target_accept_prob < 1 and positive memory.")
    if max_seconds is not None:
        max_seconds = validate_finite_float(max_seconds, "max_seconds")
        if max_seconds <= 0:
            raise ToytreeError("max_seconds must be positive.")
    shapes = dict(target.shapes)
    for name, shape in shapes.items():
        if not isinstance(name, str) or not name or not isinstance(shape, tuple):
            raise ToytreeError(
                "Coordinate blocks require nonempty names and tuple shapes."
            )
        for size in shape:
            validate_positive_int(size, "coordinate dimension")
    size = sum(int(np.prod(shape)) for shape in shapes.values())
    required = 8 * num_chains * num_samples * size
    if required > memory * 2**20:
        raise ToytreeError("Retained NUTS draws exceed max_draw_memory_mb.")
    pyro, torch = optional_pyro()
    from pyro.infer.mcmc import NUTS

    class MeasuredNUTS(NUTS):
        # Observe exploration depth without changing Pyro's trajectory. The
        # _build_tree hook is private to Pyro; its signature is covered by our
        # installed-version execution tests and recorded dependency provenance.
        last_depth = 0

        def _build_tree(self, *args, **kwargs):
            depth = args[5] if len(args) > 5 else kwargs["tree_depth"]
            self.last_depth = max(self.last_depth, int(depth) + 1)
            return super()._build_tree(*args, **kwargs)

    draws = {
        name: np.full((num_chains, num_samples) + shape, np.nan)
        for name, shape in shapes.items()
    }
    seeds = tuple(
        int(s)
        for s in get_rng(seed).integers(
            0, np.iinfo(np.uint64).max, size=num_chains, dtype=np.uint64
        )
    )
    records = []
    start = time.perf_counter()
    for chain, chain_seed in enumerate(seeds):
        begin = time.perf_counter()
        deadline = np.inf if max_seconds is None else begin + max_seconds
        record = dict(
            chain=chain,
            seed=chain_seed,
            completed_steps=0,
            retained=0,
            evaluations=0,
            divergences=[],
            max_depth_observed=0,
            transitions_reaching_max_depth=0,
            acceptance_rate=None,
            complete=False,
            stopping_reason="completed",
            error=None,
            failure=None,
        )
        stage, step, position, kernel = "initialization", 0, None, None

        def potential(params):
            if time.perf_counter() >= deadline:
                raise TimeoutError("Per-chain NUTS time limit reached.")
            record["evaluations"] += 1
            return target.potential_fn(params)

        # Do not seed NumPy's or Python's module-global RNG. Pyro's explicit
        # potential kernel uses torch randomness; initialization uses its own
        # Generator. Restoring CPU RNG also works when a chain raises.
        with torch.random.fork_rng(devices=[]):
            torch.random.default_generator.manual_seed(chain_seed)
            try:
                raw = target.initialize(np.random.default_rng(chain_seed))
                if set(raw) != set(shapes):
                    raise ToytreeError(
                        "Initial coordinate names do not match target.shapes."
                    )
                position = {}
                for name, shape in shapes.items():
                    array = np.asarray(raw[name], dtype=float)
                    if array.shape != shape or not np.isfinite(array).all():
                        raise ToytreeError(
                            "Initial coordinates must be finite with declared shapes."
                        )
                    position[name] = torch.tensor(
                        array, dtype=torch.float64, requires_grad=True
                    )
                initial_energy = potential(position)
                if initial_energy.ndim != 0 or not torch.isfinite(initial_energy):
                    raise ToytreeError("Initial potential must be finite and scalar.")
                if position:
                    gradients = torch.autograd.grad(
                        initial_energy, tuple(position.values())
                    )
                    if any(not torch.isfinite(g).all() for g in gradients):
                        raise ToytreeError("Initial potential has nonfinite gradients.")
                kernel = MeasuredNUTS(
                    potential_fn=potential,
                    target_accept_prob=accept,
                    max_tree_depth=depth,
                    full_mass=bool(full_mass),
                )
                kernel.initial_params = {k: v.detach() for k, v in position.items()}
                kernel.setup(int(warmup_steps))
                for step in range(1, warmup_steps + num_samples + 1):
                    stage = "warmup" if step <= warmup_steps else "sampling"
                    if time.perf_counter() >= deadline:
                        raise TimeoutError("Per-chain NUTS time limit reached.")
                    kernel.last_depth = 0
                    position = kernel.sample(position)
                    if any(not torch.isfinite(v).all() for v in position.values()):
                        raise FloatingPointError("NUTS returned nonfinite coordinates.")
                    record["completed_steps"] = step
                    if step > warmup_steps:
                        record["max_depth_observed"] = max(
                            record["max_depth_observed"], kernel.last_depth
                        )
                        record["transitions_reaching_max_depth"] += int(
                            kernel.last_depth == depth
                        )
                        index = step - warmup_steps - 1
                        for name, value in position.items():
                            draws[name][chain, index] = value.detach().numpy()
                        record["retained"] += 1
                record["complete"] = True
            except Exception as exc:
                record.update(
                    stopping_reason="time_limit"
                    if isinstance(exc, TimeoutError)
                    else "error",
                    error=f"{type(exc).__name__}: {exc}",
                    failure=dict(
                        stage=stage,
                        step=step,
                        position=None
                        if position is None
                        else {
                            k: v.detach().numpy().tolist() for k, v in position.items()
                        },
                    ),
                )
            finally:
                if kernel is not None:
                    if record["retained"]:
                        native = kernel.diagnostics()
                        record["divergences"] = list(native["divergences"])
                        record["acceptance_rate"] = native["acceptance rate"]
                    kernel.cleanup()
        record["seconds"] = time.perf_counter() - begin
        records.append(record)
    complete = all(r["complete"] for r in records)
    diagnostics = summarize_coordinates(draws) if complete else pd.DataFrame()
    reliable = diagnostics.empty or bool(
        (
            (diagnostics.rhat <= 1.01)
            & (diagnostics.ess_bulk >= 400)
            & (diagnostics.ess_tail >= 400)
        ).all()
    )
    converged = complete and reliable and not any(r["divergences"] for r in records)
    return NUTSResult(
        complete,
        converged,
        draws,
        diagnostics,
        pd.DataFrame(records),
        seeds,
        dict(
            version=VERSION,
            pyro=pyro.__version__,
            torch=torch.__version__,
            device="cpu",
            dtype="float64",
            num_chains=num_chains,
            num_samples=num_samples,
            warmup_steps=int(warmup_steps),
            target_accept_prob=accept,
            max_tree_depth=depth,
            full_mass=bool(full_mass),
            max_seconds=max_seconds,
            retained_array_bytes=required,
            max_draw_memory_mb=memory,
            target=dict(target.metadata),
        ),
        time.perf_counter() - start,
    )
