"""Run an optional RAxML-NG executable for DNA maximum-likelihood inference."""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
import tempfile
import time
from numbers import Integral
from pathlib import Path

import toytree
from toytree.utils import ToytreeError

__all__ = ["raxml_ng_infer"]


def _positive_integer(value, name, *, minimum=1):
    """Validate integer controls without silently truncating floats."""
    if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
        raise ToytreeError(f"{name} must be an integer >= {minimum}.")
    return int(value)


def _binary(binary_path):
    """Locate the optional executable only when the wrapper is called."""
    if binary_path is None:
        found = shutil.which("raxml-ng")
    else:
        path = Path(binary_path).expanduser().resolve()
        found = str(path) if path.is_file() and os.access(path, os.X_OK) else None
    if not found:
        raise ToytreeError(
            "Could not find an executable RAxML-NG binary. Install raxml-ng on "
            "PATH or set binary_path to its executable."
        )
    return found


def raxml_ng_infer(
    alignment,
    *,
    model="GTR+G",
    alignment_format=None,
    starting_tree=None,
    nreplicates=0,
    support_metric="fbp",
    seed=None,
    threads=1,
    binary_path=None,
    workdir=None,
    timeout=None,
):
    """Infer a DNA ML tree using an independently installed RAxML-NG binary.

    Parameters
    ----------
    alignment : Alignment or str or Path
        Aligned DNA or a FASTA/PHYLIP file. FASTA is autodetected; PHYLIP
        requires alignment_format. Inputs are not modified. At least four taxa
        are required.
    alignment_format : str or None
        Input file dialect accepted by read_alignment, e.g.
        "phylip-relaxed-sequential". Used only for file inputs.
    model : str or Path
        RAxML-NG model specification (default GTR+G), or a partition-file Path.
        Model syntax and optimization are delegated to RAxML-NG; this is not a
        Toytree NucleotideModel. A string naming an existing file is also accepted.
    starting_tree : ToyTree or str or Path or None
        Starting topology, Newick file, or RAxML-NG specification such as
        'pars{1}' or 'pars{10},rand{10}'. None uses the binary's default starts.
        Supplied trees must have exactly the alignment's unique taxon labels.
    nreplicates : int
        Zero runs --search. A positive count runs --all with that fixed number
        of bootstrap replicates, without automatic convergence stopping.
    support_metric : str
        'fbp', 'tbe', or 'fbp,tbe'. FBP counts exact unrooted split occurrences;
        TBE uses normalized transfer distances. Returned supports are converted
        from RAxML-NG percentages to proportions in [0, 1]. When both are
        requested, tree uses FBP and support_trees contains both versions.
    seed : int or None
        Positive RAxML-NG random seed. None uses the binary's time-based seed.
    threads : int
        Positive thread count, default one. Searches use one worker.
    binary_path : str or Path or None
        Explicit executable path, or resolve raxml-ng from PATH at call time.
    workdir : str or Path or None
        Empty or new output directory, retained on success or failure. Existing
        nonempty directories are rejected rather than overwritten. None uses a
        temporary directory removed after the call, including on failure.
    timeout : float or None
        Positive subprocess timeout in seconds. None imposes no time limit.

    Returns
    -------
    dict
        tree (supported primary tree if bootstrapping), best_tree (ML tree),
        bootstrap_trees (list), support_trees (metric-to-tree mapping), model
        (bestModel file text), log_likelihood (float or None), version (str or
        None), elapsed_seconds (process wall time), log, stdout,
        stderr, command (argument list), workdir (retained Path or None), files
        (output-filename-to-Path mapping, empty for temporary runs), and
        support_metric (requested metric or None without bootstrapping).
        This delegates search, bootstrap policies, and model fitting to the
        installed binary; it does not run Toytree's native inference methods.

    Raises
    ------
    ToytreeError
        For invalid controls, unavailable executables, failed/timed-out runs,
        or missing/malformed output. Process errors include captured diagnostics.

    Examples
    --------
    >>> result = toytree.external.raxml_ng_infer(alignment, model="HKY+G", seed=123)
    >>> tree = result["tree"]
    """
    threads = _positive_integer(threads, "threads")
    nreplicates = _positive_integer(nreplicates, "nreplicates", minimum=0)
    if seed is not None:
        seed = _positive_integer(seed, "seed")
    if support_metric not in ("fbp", "tbe", "fbp,tbe"):
        raise ToytreeError("support_metric must be 'fbp', 'tbe', or 'fbp,tbe'.")
    if timeout is not None:
        if isinstance(timeout, bool) or not isinstance(timeout, (int, float)):
            raise ToytreeError("timeout must be positive and finite.")
        if not math.isfinite(timeout) or timeout <= 0:
            raise ToytreeError("timeout must be positive and finite.")
    binary = _binary(binary_path)
    if not isinstance(alignment, toytree.Alignment):
        alignment = toytree.io.read_alignment(alignment, format=alignment_format)
    if alignment.nseqs < 4:
        raise ToytreeError("RAxML-NG inference requires at least four taxa.")
    if not isinstance(model, (str, Path)) or not str(model).strip():
        raise ToytreeError("model must be a RAxML-NG specification or partition file.")
    model_path = Path(model).expanduser()
    if isinstance(model, Path) or model_path.is_file():
        if not model_path.is_file():
            raise ToytreeError(f"Partition file not found: {model_path}")
        model = str(model_path.resolve())
    else:
        model = str(model)
    if workdir is None:
        directory = Path(tempfile.mkdtemp(prefix="toytree-raxml-ng-"))
    else:
        directory = Path(workdir).expanduser().resolve()
        if directory.exists() and (not directory.is_dir() or any(directory.iterdir())):
            raise ToytreeError(f"workdir must be an empty directory: {directory}")
        directory.mkdir(parents=True, exist_ok=True)
    try:
        msa = directory / "alignment.fasta"
        alignment.write(msa, format="fasta")
        prefix = directory / "result"
        command = [
            binary,
            "--all" if nreplicates else "--search",
            "--msa",
            str(msa),
            "--msa-format",
            "FASTA",
            "--data-type",
            "DNA",
            "--model",
            model,
            "--prefix",
            str(prefix),
            "--threads",
            str(threads),
            "--workers",
            "1",
        ]
        if seed is not None:
            command += ["--seed", str(seed)]
        if starting_tree is not None:
            spec = str(starting_tree)
            if isinstance(starting_tree, str) and re.fullmatch(
                r"(?:pars|rand)\{[1-9]\d*\}(?:,(?:pars|rand)\{[1-9]\d*\})*", spec
            ):
                command += ["--tree", spec]
            else:
                start = (
                    starting_tree
                    if isinstance(starting_tree, toytree.ToyTree)
                    else toytree.tree(str(starting_tree))
                )
                labels = start.get_tip_labels()
                if len(labels) != len(set(labels)) or set(labels) != set(
                    alignment.names
                ):
                    raise ToytreeError(
                        "Starting-tree tips must match alignment taxa exactly."
                    )
                path = directory / "starting-tree.nwk"
                start.write(path=str(path))
                command += ["--tree", str(path)]
        if nreplicates:
            command += ["--bs-trees", str(nreplicates), "--bs-metric", support_metric]
        started = time.perf_counter()
        try:
            process = subprocess.run(
                command,
                cwd=directory,
                capture_output=True,
                text=True,
                timeout=timeout,
                check=False,
            )
        except subprocess.TimeoutExpired as exc:
            raise ToytreeError(
                f"RAxML-NG timed out after {timeout} seconds. "
                f"stdout: {exc.stdout!r}\nstderr: {exc.stderr!r}"
            ) from exc
        except OSError as exc:
            raise ToytreeError(f"Could not execute RAxML-NG: {exc}") from exc
        elapsed = time.perf_counter() - started
        if process.returncode:
            raise ToytreeError(
                f"RAxML-NG failed (exit {process.returncode}).\n"
                f"{process.stdout}\n{process.stderr}"
            )

        def read(suffix):
            path = Path(f"{prefix}.raxml.{suffix}")
            if not path.is_file():
                raise ToytreeError(
                    f"RAxML-NG did not produce {path.name}.\n{process.stdout}"
                )
            return path.read_text()

        def parse(text):
            try:
                tree = toytree.tree(text)
            except Exception as exc:
                raise ToytreeError("Could not parse RAxML-NG output tree.") from exc
            labels = tree.get_tip_labels()
            if len(labels) != len(set(labels)) or set(labels) != set(alignment.names):
                raise ToytreeError("RAxML-NG output tips do not match alignment taxa.")
            return tree

        best = parse(read("bestTree"))
        fitted_model = read("bestModel")
        log = read("log")
        support_trees, bootstrap_trees = {}, []
        if nreplicates:
            bootstrap_trees = [
                parse(line) for line in read("bootstraps").splitlines() if line.strip()
            ]
            if len(bootstrap_trees) != nreplicates:
                raise ToytreeError("RAxML-NG returned an unexpected bootstrap count.")
            for metric in support_metric.split(","):
                suffix = "support" + metric.upper()
                if (
                    not Path(f"{prefix}.raxml.{suffix}").is_file()
                    and "," not in support_metric
                ):
                    suffix = "support"
                tree = parse(read(suffix))
                for node in tree:
                    if node.is_leaf() or node.is_root():
                        node.support = float("nan")
                    elif math.isfinite(node.support):
                        if not 0 <= node.support <= 100:
                            raise ToytreeError("RAxML-NG support is outside [0, 100].")
                        node.support /= 100
                support_trees[metric] = tree
        matches = re.findall(r"Final LogLikelihood:\s*([-+\d.eE]+)", log)
        version = re.search(r"RAxML-NG v\.?\s*(\S+)", log)
        return dict(
            tree=support_trees.get("fbp", support_trees.get("tbe", best)),
            best_tree=best,
            bootstrap_trees=bootstrap_trees,
            support_trees=support_trees,
            model=fitted_model,
            log_likelihood=float(matches[-1]) if matches else None,
            version=version.group(1) if version else None,
            elapsed_seconds=elapsed,
            log=log,
            stdout=process.stdout,
            stderr=process.stderr,
            command=command,
            workdir=directory if workdir is not None else None,
            files={p.name: p for p in directory.glob("result.raxml.*")}
            if workdir is not None
            else {},
            support_metric=support_metric if nreplicates else None,
        )
    finally:
        if workdir is None:
            shutil.rmtree(directory)
