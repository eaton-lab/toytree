"""Independent threshold chains, durable checkpoints, and bounded draw storage."""

import copy
import hashlib
import json
import multiprocessing
import os
import platform
import tempfile
import uuid
import zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack, contextmanager
from pathlib import Path

import numpy as np
import scipy

from toytree.pcm.src._shared.validation import get_rng, validate_positive_int
from toytree.utils import ToytreeError

SAMPLER_VERSION = "threshold-gibbs-v1"
STORE_VERSION = 1
_STOP_EVENT = None


def _initialize_worker(stop_event):
    """Share a cancellation flag so keyboard interruption stops workers promptly."""
    global _STOP_EVENT
    _STOP_EVENT = stop_event


def provenance(sampler="gibbs"):
    """Identify the numerical environment required for exact checkpoint replay."""
    return dict(
        sampler=SAMPLER_VERSION if sampler == "gibbs" else "threshold-blocked-v1",
        numpy=np.__version__,
        scipy=scipy.__version__,
        python=platform.python_version(),
        machine=platform.machine(),
        system=platform.system(),
        dtype="float64",
    )


def _model_provenance(model):
    """Separate experimental schedules without relabeling historical checkpoints."""
    from validation.pcm_inference.research.threshold._threshold_sampler import (
        joint_move_schedule,
    )

    result = provenance(model.sampler)
    if model.sampler == "blocked" and hasattr(model, "_joint_move_schedule"):
        result["experimental_joint_moves"] = list(joint_move_schedule(model))
    if hasattr(model, "_subtree_schedule"):
        result["experimental_subtree_schedule"] = model._subtree_schedule
    if getattr(model, "_collapsed_terminal", False):
        from validation.pcm_inference.research.threshold._threshold_collapsed import (
            VERSION,
        )

        result["experimental_collapsed_terminal"] = VERSION
    return result


def _atomic_json(path, value):
    """Publish a fully written JSON file with an atomic same-directory rename."""
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", encoding="utf8") as stream:
        json.dump(value, stream, sort_keys=True, allow_nan=False)
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)
    _sync_directory(path.parent)


def _sync_directory(path):
    """Make directory entries durable where directory fsync is supported."""
    if os.name != "nt":
        descriptor = os.open(path, os.O_RDONLY)
        try:
            os.fsync(descriptor)
        finally:
            os.close(descriptor)


@contextmanager
def _writer_lock(path, filename=".lock"):
    """Use an OS lock, automatically released even if the owning process dies."""
    path.mkdir(parents=True, exist_ok=True)
    with (path / filename).open("a+b") as stream:
        try:
            if os.name == "nt":
                import msvcrt

                stream.seek(0)
                if not stream.read(1):
                    stream.write(b"0")
                    stream.flush()
                stream.seek(0)
                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl

                fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise ToytreeError(
                "Threshold storage already has an active writer."
            ) from exc
        try:
            yield
        finally:
            if os.name == "nt":
                stream.seek(0)
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def _release_pages(array):
    """Release clean mapped pages when supported; the mapping remains usable."""
    import mmap

    mapping = getattr(array, "_mmap", None)
    if mapping is not None and hasattr(mapping, "madvise"):
        # Node-wise diagnostics read narrow, widely spaced columns. Disable
        # read-ahead, which can otherwise populate nearly the entire mapped file
        # even though the numerical workspace contains only a small block.
        mapping.madvise(mmap.MADV_RANDOM)
        mapping.madvise(mmap.MADV_DONTNEED)


def read_draw_columns(array, columns=None):
    """Copy selected mapped columns with bounded resident file pages.

    A strided NumPy copy can fault in most of a row-major mapped file through
    the OS page cache. Copy small row ranges and release their mappings before
    visiting the next range. Ordinary arrays retain their existing behavior.
    """
    if not isinstance(array, np.memmap):
        return np.asarray(array) if columns is None else array[:, :, columns]
    width = array.shape[2] if columns is None else len(columns)
    result = np.empty((*array.shape[:2], width), dtype=array.dtype)
    rows = max(1, min(256, 8 * 1024**2 // max(1, array.strides[1])))
    for chain in range(array.shape[0]):
        for start in range(0, array.shape[1], rows):
            end = min(array.shape[1], start + rows)
            source = array[chain, start:end]
            result[chain, start:end] = source if columns is None else source[:, columns]
            _release_pages(array)
    return result


def _fill(array, value):
    """Initialize mapped storage in bounded chunks rather than touching all RAM."""
    flat = array.reshape(-1)
    for start in range(0, flat.size, 1_000_000):
        flat[start : start + 1_000_000] = value
        if isinstance(array, np.memmap):
            array.flush()
            _release_pages(array)


def _digest(liabilities, cuts, start, end):
    """Hash committed draw rows in bounded buffers, including their thresholds."""
    digest = hashlib.sha256()
    for array in (liabilities, cuts):
        rows = max(1, 1_000_000 // max(1, array.shape[-1]))
        for offset in range(start, end, rows):
            block = np.ascontiguousarray(array[offset : min(end, offset + rows)])
            digest.update(memoryview(block).cast("B"))
            _release_pages(array)
    return digest.hexdigest()


def _save_checkpoint(directory, chain, state, arrays, blocks):
    """Commit draws before publishing the matching state and RNG position."""
    for array in arrays:
        array.flush()
        with open(array.filename, "rb") as stream:
            os.fsync(stream.fileno())
    start = blocks[-1][1] if blocks else 0
    end = state["saved"]
    if end > start:
        blocks.append(
            [start, end, _digest(arrays[0][chain], arrays[1][chain], start, end)]
        )
    metadata = {
        key: value
        for key, value in state.items()
        if key not in {"values", "logs", "cuts"}
    }
    metadata["blocks"] = blocks
    path = directory / f"chain-{chain}.npz"
    temporary = path.with_suffix(".tmp")
    with temporary.open("wb") as stream:
        np.savez(
            stream,
            values=state["values"],
            logs=state["logs"],
            cuts=state["cuts"],
            metadata=np.asarray(json.dumps(metadata, allow_nan=False)),
        )
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)
    _sync_directory(directory)


def _read_checkpoint(directory, chain, arrays, model, burnin, thin, nsteps):
    """Validate a committed state and all referenced draw blocks before reuse."""
    path = directory / f"chain-{chain}.npz"
    if not path.exists():
        return None, []
    with np.load(path, allow_pickle=False) as archive:
        state = json.loads(str(archive["metadata"]))
        blocks = state.pop("blocks")
        for name in ("values", "logs", "cuts"):
            state[name] = archive[name].copy()
    completed, saved = state["completed"], state["saved"]
    if getattr(model, "sampler", "gibbs") == "blocked":
        from validation.pcm_inference.research.threshold._threshold_sampler import (
            joint_move_schedule,
        )

        schedule = joint_move_schedule(model)
        for move in ("scale", "shift"):
            proposals = state.get(f"{move}_proposals")
            accepts = state.get(f"{move}_accepts")
            expected_proposals = (
                completed
                if move in schedule
                and (
                    move == "scale"
                    or model.free_thresholds
                    and model.root_fixed is None
                )
                else 0
            )
            if (
                type(proposals) is not int
                or type(accepts) is not int
                or proposals != expected_proposals
                or not 0 <= accepts <= proposals
            ):
                raise ValueError("Invalid blocked move counters in checkpoint.")
    expected = len(range(burnin, completed, thin)) if completed > burnin else 0
    if not 0 <= completed <= nsteps or saved != expected:
        raise ValueError("Invalid checkpoint iteration counts.")
    if (
        state["values"].shape != (model.ngroups,)
        or state["cuts"].shape != (model.nstates - 1,)
        or state["logs"].shape
        != ((model.nstates - 2,) if model.free_thresholds else (0,))
    ):
        raise ValueError("Invalid checkpoint state dimensions.")
    if not np.isfinite(model.joint_log_density(state["values"], state["logs"])):
        raise ValueError("Checkpoint state violates model support.")
    from toytree.pcm.src.threshold._threshold_model import cuts_from_log_gaps

    expected_cuts = (
        cuts_from_log_gaps(state["logs"])
        if model.free_thresholds
        else model.fixed_thresholds
    )
    if not np.array_equal(expected_cuts, state["cuts"]):
        raise ValueError("Checkpoint thresholds conflict with its state.")
    previous = 0
    for start, end, digest in blocks:
        if start != previous or not start < end <= saved:
            raise ValueError("Invalid checkpoint draw blocks.")
        if _digest(arrays[0][chain], arrays[1][chain], start, end) != digest:
            raise ValueError("Checkpoint draw checksum mismatch.")
        previous = end
    if previous != saved:
        raise ValueError("Checkpoint does not cover its committed draws.")
    # Assignment validates the serialized bit-generator state without drawing.
    np.random.default_rng().bit_generator.state = state["rng"]
    return state, blocks


def _run_chain(*args):
    """Keep a per-chain lock while workers can write, even after parent death."""
    destination = args[6]
    if isinstance(destination, str):
        with _writer_lock(Path(destination), f"chain-{args[1]}.lock"):
            return _run_chain_unlocked(*args)
    return _run_chain_unlocked(*args)


def _run_chain_unlocked(
    model,
    chain,
    seed,
    nsteps,
    burnin,
    thin,
    destination,
    checkpoint_interval,
    initial=None,
    blocks=None,
):
    """Advance one independent chain; workers return records, never full traces."""
    from validation.pcm_inference.research.threshold import _threshold_sampler as kernel

    persistent = isinstance(destination, str)
    if persistent:
        directory = Path(destination)
        arrays = tuple(
            np.load(directory / name, mmap_mode="r+", allow_pickle=False)
            for name in ("liabilities.npy", "thresholds.npy")
        )
    else:
        arrays = destination
    sampler = kernel.TruncatedNormal(np.random.default_rng(seed))
    saved = completed = 0
    unflushed_bytes = 0
    error = None
    blocks = list(blocks or [])
    try:
        if initial is None:
            values, logs, cuts = kernel._initial_state(model, sampler)
        else:
            values, logs, cuts = (initial[k].copy() for k in ("values", "logs", "cuts"))
            saved, completed = initial["saved"], initial["completed"]
            sampler.rng.bit_generator.state = initial["rng"]
            for key in ("proposals", "rejections", "roundoff_corrections"):
                setattr(sampler, key, initial[key])
            for key in (
                "scale_proposals",
                "scale_accepts",
                "shift_proposals",
                "shift_accepts",
            ):
                if model.sampler == "blocked" and key not in initial:
                    raise ToytreeError(
                        "Blocked sampler checkpoint is missing move counters."
                    )
                setattr(sampler, key, initial.get(key, 0))
        for step in range(completed, nsteps):
            if _STOP_EVENT is not None and _STOP_EVENT.is_set():
                raise ToytreeError("Sampling cancelled before the next sweep.")
            cuts = kernel._sweep(model, values, logs, cuts, sampler)
            completed = step + 1
            if step >= burnin and (step - burnin) % thin == 0:
                arrays[0][chain, saved] = values
                arrays[1][chain, saved] = cuts
                saved += 1
                if persistent:
                    unflushed_bytes += values.nbytes + cuts.nbytes
                    if unflushed_bytes >= 8 * 1024**2:
                        # Paging is independent of checkpoint frequency. Long
                        # intervals must not retain the entire written trace.
                        for array in arrays:
                            array.flush()
                            _release_pages(array)
                        unflushed_bytes = 0
            if persistent and (
                completed % checkpoint_interval == 0 or completed == nsteps
            ):
                state = dict(
                    values=values,
                    logs=logs,
                    cuts=cuts,
                    saved=saved,
                    completed=completed,
                    rng=sampler.rng.bit_generator.state,
                    proposals=sampler.proposals,
                    rejections=sampler.rejections,
                    roundoff_corrections=sampler.roundoff_corrections,
                )
                if model.sampler == "blocked":
                    state.update(
                        {
                            key: getattr(sampler, key)
                            for key in (
                                "scale_proposals",
                                "scale_accepts",
                                "shift_proposals",
                                "shift_accepts",
                            )
                        }
                    )
                _save_checkpoint(directory, chain, state, arrays, blocks)
    except (ToytreeError, FloatingPointError, ValueError, OSError) as exc:
        error = f"{type(exc).__name__}: {exc}"
    # A failed sweep can mutate latent state: only periodic successful checkpoints
    # may be resumed. Completed draw rows remain inspectable in this result.
    record = dict(
        chain=chain,
        seed=int(seed),
        completed_sweeps=completed,
        retained_draws=saved,
        error=error,
        conditional_proposals=sampler.proposals,
        conditional_rejections=sampler.rejections,
        roundoff_corrections=sampler.roundoff_corrections,
    )

    if model.sampler == "blocked":
        record.update(
            {
                key: getattr(sampler, key)
                for key in (
                    "scale_proposals",
                    "scale_accepts",
                    "shift_proposals",
                    "shift_accepts",
                )
            }
        )
    return record


def _allocate(directory, shapes):
    """Allocate float64 arrays with explicit missing tails."""
    arrays = []
    for name, shape in zip(("liabilities.npy", "thresholds.npy"), shapes):
        array = np.lib.format.open_memmap(
            directory / name, mode="w+", dtype="float64", shape=shape
        )
        _fill(array, np.nan)
        arrays.append(array)
    return tuple(arrays)


def _prepare_store(path, model, controls, shapes, seed, resume, locks):
    """Create a fresh generation, preserving arrays held by previous results."""
    config = dict(
        version=STORE_VERSION,
        fingerprint=model.fingerprint,
        nchains=controls[0],
        burnin=controls[2],
        thin=controls[3],
        environment=_model_provenance(model),
    )
    old_arrays = None
    initial = [None] * controls[0]
    blocks = [[] for _ in initial]
    manifest = path / "manifest.json"
    if resume:
        try:
            old = json.loads(manifest.read_text())
            if any(old[key] != value for key, value in config.items()):
                raise ValueError(
                    "Model, sampling configuration, or numerical environment differs."
                )
            if controls[1] < old["nsteps"]:
                raise ValueError("nsteps cannot decrease when resuming.")
            generation = old["generation"]
            if len(generation) != 32 or any(
                c not in "0123456789abcdef" for c in generation
            ):
                raise ValueError("Invalid storage generation.")
            directory = path / generation
            if not directory.is_dir():
                raise ValueError("Storage generation is missing.")
            for chain in range(controls[0]):
                locks.enter_context(_writer_lock(directory, f"chain-{chain}.lock"))
            old_arrays = tuple(
                np.load(directory / name, mmap_mode="r", allow_pickle=False)
                for name in ("liabilities.npy", "thresholds.npy")
            )
            count = len(range(controls[2], old["nsteps"], controls[3]))
            expected = (
                (controls[0], count, model.ngroups),
                (controls[0], count, model.nstates - 1),
            )
            if any(
                a.shape != shape or a.dtype != np.dtype("float64")
                for a, shape in zip(old_arrays, expected)
            ):
                raise ValueError("Stored draw dimensions or dtype are invalid.")
            seeds = tuple(old["seeds"])
            if len(seeds) != controls[0] or any(
                type(s) is not int or s < 0 for s in seeds
            ):
                raise ValueError("Invalid saved chain seeds.")
            for chain in range(controls[0]):
                initial[chain], blocks[chain] = _read_checkpoint(
                    directory,
                    chain,
                    old_arrays,
                    model,
                    controls[2],
                    controls[3],
                    old["nsteps"],
                )
        except (
            OSError,
            ValueError,
            KeyError,
            TypeError,
            EOFError,
            zipfile.BadZipFile,
        ) as exc:
            raise ToytreeError(f"Cannot resume threshold storage: {exc}") from exc
    else:
        if any(p.name != ".lock" for p in path.iterdir()):
            raise ToytreeError(
                "storage_path must be empty for a new run; "
                "use resume=True for an existing run."
            )
        seeds = tuple(
            int(s)
            for s in get_rng(seed).integers(
                0, np.iinfo(np.uint64).max, size=controls[0], dtype=np.uint64
            )
        )
    directory = path / uuid.uuid4().hex
    directory.mkdir()
    arrays = _allocate(directory, shapes)
    if old_arrays is not None:
        for chain, state in enumerate(initial):
            if state is None:
                continue
            for source, target in zip(old_arrays, arrays):
                rows = max(1, 1_000_000 // source.shape[-1])
                for start in range(0, state["saved"], rows):
                    end = min(state["saved"], start + rows)
                    target[chain, start:end] = source[chain, start:end]
                    target.flush()
                    _release_pages(source)
                    _release_pages(target)
            _save_checkpoint(directory, chain, state, arrays, blocks[chain])
    config.update(nsteps=controls[1], seeds=seeds, generation=directory.name)
    _atomic_json(manifest, config)
    return directory, arrays, seeds, initial, blocks


def execute_chains(
    model,
    *,
    nchains,
    nsteps,
    burnin,
    thin,
    seed,
    njobs=1,
    storage_path=None,
    checkpoint_interval=1000,
    resume=False,
    sampler="gibbs",
):
    """Dispatch chains with stable seeds and optional durable mapped storage."""
    from toytree.pcm.src._shared.validation import validate_bool
    from validation.pcm_inference.research.threshold._threshold_sampler import (
        sampling_controls,
    )

    if not isinstance(sampler, str) or sampler not in ("gibbs", "blocked"):
        raise ToytreeError("sampler must be 'gibbs' or 'blocked'.")
    model = copy.copy(model)
    model.sampler = sampler
    if hasattr(model, "_collapsed_terminal"):
        if (
            model._collapsed_terminal is not True
            or sampler != "gibbs"
            or any(
                hasattr(model, key)
                for key in ("_subtree_schedule", "_joint_move_schedule")
            )
        ):
            raise ToytreeError("Invalid experimental collapsed sampler configuration.")
        from validation.pcm_inference.research.threshold._threshold_collapsed import (
            CollapsedGeometry,
        )

        model._collapsed_geometry = CollapsedGeometry(model)
    # Research schedules are fixed before drawing and recorded in checkpoints.
    schedule = getattr(model, "_subtree_schedule", "single")
    if not isinstance(schedule, str) or schedule not in (
        "single",
        "uniform4",
        "size_balanced",
    ):
        raise ToytreeError("Invalid internal threshold subtree schedule.")
    roots = model.subtree_roots
    if schedule == "uniform4":
        model._subtree_pools = (roots,) * 4
    elif schedule == "size_balanced":
        # Log2 bins cover small clades and deep subtrees. Each conditional
        # preserves the target, so their fixed composition preserves it too.
        bins = np.floor(np.log2(model.subtree_size[roots])).astype(int)
        model._subtree_pools = tuple(roots[bins == b] for b in np.unique(bins))
    if sampler == "blocked":
        from validation.pcm_inference.research.threshold._threshold_sampler import (
            joint_move_schedule,
        )

        schedule = joint_move_schedule(model)
        if not isinstance(schedule, tuple) or schedule not in (
            (),
            ("scale",),
            ("shift",),
            ("scale", "shift"),
        ):
            raise ToytreeError("Invalid internal threshold joint-move schedule.")
    controls = sampling_controls(nchains, nsteps, burnin, thin)
    nchains, nsteps, burnin, thin, steps = controls
    njobs = validate_positive_int(njobs, "njobs")
    checkpoint_interval = validate_positive_int(
        checkpoint_interval, "checkpoint_interval"
    )
    resume = validate_bool(resume, "resume")
    if resume and (storage_path is None or seed is not None):
        raise ToytreeError(
            "resume=True requires storage_path and seed=None; "
            "saved RNG states are reused."
        )
    if storage_path is not None and not isinstance(storage_path, (str, os.PathLike)):
        raise ToytreeError("storage_path must be a directory path or None.")
    if isinstance(storage_path, str) and not storage_path.strip():
        raise ToytreeError("storage_path must be a nonempty directory path.")
    shapes = (
        (nchains, len(steps), model.ngroups),
        (nchains, len(steps), model.nstates - 1),
    )

    def dispatch(directory, arrays, seeds, initial, blocks):
        # The tree object may carry arbitrary user data; workers need only the
        # validated numerical geometry and constraints, never that object graph.
        numerical_model = copy.copy(model)
        numerical_model.tree = None
        destination = str(directory) if directory is not None else arrays
        arguments = [
            (
                numerical_model,
                chain,
                int(seeds[chain]),
                nsteps,
                burnin,
                thin,
                destination,
                checkpoint_interval,
                initial[chain],
                blocks[chain],
            )
            for chain in range(nchains)
        ]
        if njobs == 1:
            return [_run_chain(*args) for args in arguments]
        records = [None] * nchains
        context = multiprocessing.get_context("spawn")
        stop_event = context.Event()
        with ProcessPoolExecutor(
            max_workers=min(njobs, nchains),
            mp_context=context,
            initializer=_initialize_worker,
            initargs=(stop_event,),
        ) as pool:
            futures = {}
            try:
                futures = {
                    pool.submit(_run_chain, *args): chain
                    for chain, args in enumerate(arguments)
                }
                for future in as_completed(futures):
                    chain = futures[future]
                    try:
                        records[chain] = future.result()
                    except Exception as exc:
                        # Abrupt worker death may break other pending futures. Read
                        # only their durable prefixes, never infer completion from data.
                        state, _ = _read_checkpoint(
                            directory, chain, arrays, model, burnin, thin, nsteps
                        )
                        saved = state["saved"] if state else 0
                        for array in arrays:
                            _fill(array[chain, saved:], np.nan)
                        records[chain] = dict(
                            chain=chain,
                            seed=int(seeds[chain]),
                            completed_sweeps=state["completed"] if state else 0,
                            retained_draws=saved,
                            error=f"{type(exc).__name__}: {exc}",
                            conditional_proposals=state["proposals"] if state else 0,
                            conditional_rejections=state["rejections"] if state else 0,
                            roundoff_corrections=state["roundoff_corrections"]
                            if state
                            else 0,
                        )
                        if model.sampler == "blocked":
                            records[chain].update(
                                {
                                    key: state.get(key, 0) if state else 0
                                    for key in (
                                        "scale_proposals",
                                        "scale_accepts",
                                        "shift_proposals",
                                        "shift_accepts",
                                    )
                                }
                            )
            except BaseException:
                stop_event.set()
                for future in futures:
                    future.cancel()
                raise
        return records

    def run(path):
        with ExitStack() as locks:
            directory, arrays, seeds, initial, blocks = _prepare_store(
                path, model, controls, shapes, seed, resume, locks
            )
        records = dispatch(directory, arrays, seeds, initial, blocks)
        for array in arrays:
            array.flush()
            _release_pages(array)
        # Close write handles before opening the immutable result views.
        del arrays
        arrays = tuple(
            np.load(directory / name, mmap_mode="r", allow_pickle=False)
            for name in ("liabilities.npy", "thresholds.npy")
        )
        return arrays, seeds, records

    if storage_path is not None:
        path = Path(storage_path).expanduser().resolve()
        with _writer_lock(path):
            arrays, seeds, records = run(path)
    elif njobs > 1:
        with tempfile.TemporaryDirectory(prefix="toytree-threshold-") as temporary:
            arrays, seeds, records = run(Path(temporary))
            mapped = arrays
            arrays = tuple(np.array(a) for a in mapped)
            del mapped
        path = None
    else:
        arrays = tuple(np.full(shape, np.nan) for shape in shapes)
        seeds = tuple(
            int(s)
            for s in get_rng(seed).integers(
                0, np.iinfo(np.uint64).max, size=nchains, dtype=np.uint64
            )
        )
        records = dispatch(
            None, arrays, seeds, [None] * nchains, [[] for _ in range(nchains)]
        )
        path = None
    return dict(
        group_liability_draws=arrays[0],
        threshold_draws=arrays[1],
        chain_diagnostics=records,
        sample_steps=steps,
        chain_seeds=seeds,
        storage_path=str(path) if path is not None else None,
        execution_provenance=_model_provenance(model),
    )
