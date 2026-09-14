#!/usr/bin/env python
"""Run independent generator studies with resumable sampling and separate scoring.

Each task is one suite/case with its own deterministic SeedSequence stream.
Numeric simulation arrays stay in an ignored cache; compact scored evidence is
published separately. Scoring never calls a sampler. The sole cache migration
path requires an explicitly supplied, verified historical source snapshot.
"""

from __future__ import annotations

import argparse
import ast
import copy
import hashlib
import importlib
import json
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import patsy
import scipy

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
import toytree  # noqa: E402

DIRECTORY = Path(__file__).resolve().parent
RUNNER_SHA256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
SUITES = ("multivariate", "pgls", "pglm", "threshold", "hidden", "correlated")
BASE_SEED = 20260920
CACHE_VERSION = 2


def load_suite(suite):
    """Import an independent simulation suite by its registered name."""
    return importlib.import_module(f"validation.pcm_simulation.run_{suite}_analytic")


def digest_json(value):
    """Hash canonical JSON without accepting nonfinite numeric metadata."""
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


class _SemanticAST(ast.NodeTransformer):
    """Ignore docstrings while retaining executable syntax and constants."""

    def _strip(self, node):
        self.generic_visit(node)
        if node.body and isinstance(node.body[0], ast.Expr):
            value = node.body[0].value
            if isinstance(value, ast.Constant) and isinstance(value.value, str):
                node.body.pop(0)
        return node

    visit_Module = _strip
    visit_FunctionDef = _strip
    visit_AsyncFunctionDef = _strip
    visit_ClassDef = _strip


def _dump(node):
    """Return location-free executable syntax, independent of formatting."""
    return ast.dump(_SemanticAST().visit(copy.deepcopy(node)), include_attributes=False)


def source_provenance(module, source_root=None):
    """Return raw hashes of production code and the suite's independent source."""
    source_root = ROOT if source_root is None else Path(source_root)
    relative = Path(module.__file__).resolve().relative_to(ROOT)
    paths = sorted((source_root / "toytree").rglob("*.py")) + [source_root / relative]
    return {
        str(path.relative_to(source_root)): hashlib.sha256(
            path.read_bytes()
        ).hexdigest()
        for path in paths
    }


def _sampler_dependencies(relative, source_root, roots=("sample_case",), seen=None):
    """Trace suite globals and local imported helpers used by the sampler.

    All production modules are fingerprinted separately. Other local imports
    are followed recursively; importing a module namespace conservatively
    includes that entire module. Top-level side effects are always retained.
    """
    source_root = Path(source_root)
    seen = set() if seen is None else seen
    identity = (str(relative), tuple(roots))
    if identity in seen:
        return {}
    seen.add(identity)
    path = source_root / relative
    if not path.exists():
        raise FileNotFoundError(
            f"Sampling dependency missing from source snapshot: {relative}"
        )
    tree = ast.parse(path.read_text())
    bindings = {}
    side_effects = []
    for statement in tree.body:
        if isinstance(statement, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            names = [statement.name]
        elif isinstance(statement, (ast.Import, ast.ImportFrom)):
            names = [
                alias.asname
                or (
                    alias.name.split(".")[0]
                    if isinstance(statement, ast.Import)
                    else alias.name
                )
                for alias in statement.names
            ]
        elif isinstance(statement, (ast.Assign, ast.AnnAssign)):
            targets = (
                statement.targets
                if isinstance(statement, ast.Assign)
                else [statement.target]
            )
            names = [
                node.id
                for target in targets
                for node in ast.walk(target)
                if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store)
            ]
        else:
            names = []
            # A script entry point is not executed when importing a suite.
            guard = isinstance(statement, ast.If) and "__name__" in {
                node.id
                for node in ast.walk(statement.test)
                if isinstance(node, ast.Name)
            }
            docstring = (
                isinstance(statement, ast.Expr)
                and isinstance(statement.value, ast.Constant)
                and isinstance(statement.value.value, str)
            )
            if not guard and not docstring:
                side_effects.append(statement)
        for name in names:
            bindings.setdefault(name, []).append(statement)
    selected = {id(node): node for node in side_effects}
    pending = list(roots)
    if roots == ("*",):
        pending = list(bindings)
    pending.extend(
        node.id
        for statement in side_effects
        for node in ast.walk(statement)
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load)
    )
    visited = set()
    while pending:
        name = pending.pop()
        if name in visited:
            continue
        visited.add(name)
        for statement in bindings.get(name, []):
            selected[id(statement)] = statement
            pending.extend(
                node.id
                for node in ast.walk(statement)
                if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load)
            )
    statements = [node for node in tree.body if id(node) in selected]
    result = {str(relative): [_dump(node) for node in statements]}
    package = list(Path(relative).with_suffix("").parts[:-1])
    for statement in statements:
        for node in ast.walk(statement):
            if not isinstance(node, (ast.Import, ast.ImportFrom)):
                continue
            if isinstance(node, ast.Import):
                imports = [(alias.name, ("*",)) for alias in node.names]
            else:
                base = node.module or ""
                if node.level:
                    base = ".".join(
                        package[: len(package) - node.level + 1]
                        + ([base] if base else [])
                    )
                imports = [(base, tuple(alias.name for alias in node.names))]
            for dotted, requested in imports:
                candidate = Path(*dotted.split("."))
                local = candidate.with_suffix(".py")
                if not (source_root / local).exists():
                    local = candidate / "__init__.py"
                if not (source_root / local).exists() or local.parts[0] == "toytree":
                    continue
                nested = _sampler_dependencies(local, source_root, requested, seen)
                # Different entry points can reach different parts of one module.
                for name, dumps in nested.items():
                    result[name] = sorted(set(result.get(name, []) + dumps))
    return result


def sampling_provenance(module, source_root=None):
    """Separate semantic sampling identity from raw audit source evidence."""
    source_root = ROOT if source_root is None else Path(source_root)
    raw = source_provenance(module, source_root)
    production = {}
    for name in raw:
        if not name.startswith("toytree/"):
            continue
        try:
            production[name] = _dump(ast.parse((source_root / name).read_text()))
        except SyntaxError:
            # The repository retains some non-imported draft scripts with
            # incomplete syntax. Their bytes remain conservatively fingerprinted.
            production[name] = {"unparseable_python_raw_sha256": raw[name]}
    relative = Path(module.__file__).resolve().relative_to(ROOT)
    dependencies = _sampler_dependencies(relative, source_root)
    for name in dependencies:
        raw[name] = hashlib.sha256((source_root / name).read_bytes()).hexdigest()
    return dict(
        sampling_digest=digest_json(dict(production=production, sampler=dependencies)),
        source_sha256=raw,
    )


def scoring_provenance(module):
    """Record current scoring code, including its imported local references."""
    raw = source_provenance(module)
    relative = Path(module.__file__).resolve().relative_to(ROOT)
    dependencies = _sampler_dependencies(relative, ROOT, roots=("score_case",))
    for name in dependencies:
        raw[name] = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
    return raw


def verify_sampling_provenance(module, expected):
    """Reject source changes before labeling newly generated arrays as stable."""
    if sampling_provenance(module) != expected:
        raise RuntimeError(
            "Source changed during sampling; unpublished draws discarded"
        )


def _write_cache(path, samples, spec, seconds, provenance):
    """Atomically save numeric draws and their original sampling evidence."""
    if (
        samples.dtype.kind not in "fiu"
        or len(samples) != spec["nreplicates"]
        or not np.isfinite(samples).all()
    ):
        raise ValueError(
            "Cache must contain finite numeric arrays with replicate as first axis"
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(f".{os.getpid()}.tmp")
    with temporary.open("wb") as stream:
        np.savez_compressed(
            stream,
            samples=samples,
            spec=json.dumps(spec, sort_keys=True),
            sampling_seconds=seconds,
            provenance=json.dumps(provenance, sort_keys=True),
        )
    temporary.replace(path)


def _migrate_v1(spec, cache_dir, module, snapshot):
    """Reuse v1 arrays only after verifying their exact historical source tree."""
    if snapshot is None:
        return None
    snapshot = Path(snapshot)
    legacy_sources = source_provenance(module, snapshot)
    original = sampling_provenance(module, snapshot)
    # The old format recorded no additional local validation dependencies.
    if set(original["source_sha256"]) != set(legacy_sources):
        raise ValueError(
            "Legacy snapshot lacks independently recorded sampling dependencies"
        )
    if original["sampling_digest"] != spec["sampling_digest"]:
        raise ValueError(
            "Legacy sampling code differs semantically; resimulation required"
        )
    environment_file = snapshot / "environment.json"
    if not environment_file.exists():
        raise ValueError(
            "Migration requires an environment snapshot from the original active run"
        )
    environment = json.loads(environment_file.read_text())
    environment_versions = environment.get("versions", {})
    if environment_versions != spec["versions"]:
        raise ValueError(
            "Legacy environment snapshot differs from current sampling versions"
        )
    matches = []
    for path in Path(cache_dir).glob(f"{spec['suite']}-{spec['case']}-*.npz"):
        with np.load(path, allow_pickle=False) as saved:
            old = json.loads(str(saved["spec"].item()))
            if old.get("cache_version") != 1:
                continue
            fields = (
                "suite",
                "case",
                "nreplicates",
                "seed",
                "configuration",
            )
            if any(old.get(field) != spec[field] for field in fields) or any(
                environment_versions.get(key) != value
                for key, value in old["versions"].items()
            ):
                continue
            if old["source_digest"] != digest_json(legacy_sources):
                continue
            matches.append(
                (
                    path,
                    old,
                    saved["samples"].copy(),
                    float(saved["sampling_seconds"].item()),
                )
            )
    if not matches:
        raise FileNotFoundError(
            "No legacy cache matches the verified snapshot and task configuration"
        )
    if len(matches) > 1:
        raise ValueError(
            "Multiple legacy caches match; select an unambiguous cache directory"
        )
    path, old, samples, seconds = matches[0]
    provenance = dict(
        source_sha256=legacy_sources,
        sampling_digest=original["sampling_digest"],
        legacy_cache_key=digest_json(old),
        legacy_source_digest=old["source_digest"],
        legacy_cache_file=path.name,
        legacy_spec=old,
        supplemented_environment_snapshot=environment,
    )
    old_runner = snapshot / Path(__file__).resolve().relative_to(ROOT)
    if old_runner.exists():
        provenance["runner_sha256"] = hashlib.sha256(
            old_runner.read_bytes()
        ).hexdigest()
    return samples, seconds, provenance


def task_seed(base_seed, suite, case):
    """Stable independent streams, unchanged by case order or worker count."""
    identity = hashlib.sha256(f"{suite}/{case}".encode()).digest()
    words = np.frombuffer(identity[:16], dtype="<u4").tolist()
    return int(np.random.SeedSequence([base_seed, *words]).generate_state(1)[0])


def runtime_versions():
    """Record numerical and formula libraries affecting the sampling path."""
    return dict(
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        toytree=toytree.__version__,
        pandas=pd.__version__,
        patsy=patsy.__version__,
    )


def task_spec(suite, case, nreplicates, base_seed, sources, configuration):
    """Construct a task identity containing only sampling-relevant evidence."""
    return dict(
        cache_version=CACHE_VERSION,
        suite=suite,
        case=case,
        nreplicates=nreplicates,
        seed=task_seed(base_seed, suite, case),
        configuration=configuration,
        sampling_digest=sources["sampling_digest"],
        versions=runtime_versions(),
    )


def execute_task(spec, cache_dir, stage, provenance=None, migrate_v1_from=None):
    """Load or create draws, allowing only explicitly verified legacy migration."""
    module = load_suite(spec["suite"])
    cache_dir = Path(cache_dir)
    key = digest_json(spec)
    path = cache_dir / f"{spec['suite']}-{spec['case']}-{key[:20]}.npz"
    start = time.perf_counter()
    cached = path.exists()
    sampling_seconds = 0.0
    if provenance is not None:
        verify_sampling_provenance(module, provenance)
    if cached:
        with np.load(path, allow_pickle=False) as saved:
            if json.loads(str(saved["spec"].item())) != spec:
                raise ValueError(f"Cache provenance mismatch: {path}")
            samples = saved["samples"]
            sampling_seconds = float(saved["sampling_seconds"].item())
            sampled_provenance = json.loads(str(saved["provenance"].item()))
    else:
        migrated = _migrate_v1(spec, cache_dir, module, migrate_v1_from)
        if migrated is not None:
            samples, sampling_seconds, sampled_provenance = migrated
            if provenance is not None:
                verify_sampling_provenance(module, provenance)
            _write_cache(path, samples, spec, sampling_seconds, sampled_provenance)
            cached = True
        elif stage == "score":
            raise FileNotFoundError(
                f"Matching simulation cache missing: {path}; run --stage simulate first"
            )
        else:
            if provenance is None:
                raise ValueError(
                    "New sampling requires raw and semantic source provenance"
                )
            sample_start = time.perf_counter()
            samples = np.asarray(
                module.sample_case(spec["case"], spec["nreplicates"], spec["seed"])
            )
            sampling_seconds = time.perf_counter() - sample_start
            sampled_provenance = dict(
                provenance,
                runner_sha256=RUNNER_SHA256,
            )
            verify_sampling_provenance(module, provenance)
            _write_cache(path, samples, spec, sampling_seconds, sampled_provenance)
    if (
        samples.dtype.kind not in "fiu"
        or len(samples) != spec["nreplicates"]
        or not np.isfinite(samples).all()
    ):
        raise ValueError(
            "Cache must contain finite numeric arrays with replicate as first axis"
        )
    result = dict(
        case=spec["case"],
        configuration=spec["configuration"],
        nreplicates=spec["nreplicates"],
        seed=spec["seed"],
    )
    if stage != "simulate":
        result.update(module.score_case(spec["case"], samples))
    result.update(
        cache_key=key,
        cache_reused=cached,
        sampling_seconds=sampling_seconds,
        sampling_provenance=sampled_provenance,
        scoring_seconds=0.0
        if stage == "simulate"
        else time.perf_counter() - start - (0.0 if cached else sampling_seconds),
    )
    return spec["suite"], result


def main(argv=None):
    """Run selected tasks and publish separate sampling/scoring provenance."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", nargs="+", choices=(*SUITES, "all"), default=["all"])
    parser.add_argument(
        "--mode", choices=("quick", "confirmation"), default="confirmation"
    )
    parser.add_argument("--stage", choices=("simulate", "score", "all"), default="all")
    parser.add_argument("--workers", type=int, default=min(3, os.cpu_count() or 1))
    parser.add_argument("--seed", type=int, default=BASE_SEED)
    parser.add_argument(
        "--nreplicates",
        type=int,
        help="Override 3000 quick / 20000 confirmation draws per case",
    )
    parser.add_argument("--cache-dir", type=Path, default=DIRECTORY / "cache-v1")
    parser.add_argument("--output-dir", type=Path, default=DIRECTORY)
    parser.add_argument(
        "--migrate-v1-from",
        type=Path,
        help="Verified historical source snapshot for explicit safe v1 cache migration",
    )
    args = parser.parse_args(argv)
    count = (
        args.nreplicates
        if args.nreplicates is not None
        else (3000 if args.mode == "quick" else 20000)
    )
    if count < 2 or args.workers < 1 or args.seed < 0:
        parser.error("Require nreplicates>=2, workers>=1 and seed>=0")
    suites = list(SUITES) if "all" in args.suite else list(dict.fromkeys(args.suite))
    tasks = []
    sources = {}
    score_sources = {}
    records = {suite: [] for suite in suites}
    for suite in suites:
        module = load_suite(suite)
        sources[suite] = sampling_provenance(module)
        if args.stage != "simulate":
            score_sources[suite] = scoring_provenance(module)
        for case, configuration in module.CASES.items():
            tasks.append(
                task_spec(suite, case, count, args.seed, sources[suite], configuration)
            )
    # Suite modules may be edited only before a run; verify fingerprints again
    # before publishing so a long run never labels old draws as current code.
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(
                execute_task,
                spec,
                args.cache_dir,
                args.stage,
                sources[spec["suite"]],
                args.migrate_v1_from,
            ): spec
            for spec in tasks
        }
        for future in as_completed(futures):
            suite, result = future.result()
            records[suite].append(result)
            print(
                f"{suite}/{result['case']}: "
                f"passed={result.get('passed','not scored')} "
                f"cached={result['cache_reused']} "
                f"sampling={result['sampling_seconds']:.1f}s",
                flush=True,
            )
    # This gate also applies when no scoring/publication was requested.
    for suite in suites:
        module = load_suite(suite)
        verify_sampling_provenance(module, sources[suite])
        if (
            args.stage != "simulate"
            and scoring_provenance(module) != score_sources[suite]
        ):
            raise RuntimeError(f"Scoring source changed during {suite} study")
    if args.stage == "simulate":
        return 0
    args.output_dir.mkdir(parents=True, exist_ok=True)
    passed = True
    for suite in suites:
        module = load_suite(suite)
        if sampling_provenance(module) != sources[suite]:
            raise RuntimeError(
                f"Source changed during {suite} study; rerun using current provenance"
            )
        case_order = list(module.CASES)
        results = sorted(
            records[suite], key=lambda result: case_order.index(result["case"])
        )
        sample_manifests = {}
        for result in results:
            provenance = result.pop("sampling_provenance")
            identity = digest_json(provenance)
            sample_manifests[identity] = provenance
            result["sampling_provenance_id"] = identity
        record = dict(
            study=f"Independent public {suite} simulation",
            mode=args.mode,
            base_seed=args.seed,
            sampling_provenance=sample_manifests,
            family_error_probability_bound=module.FAMILY_ERROR,
            source_sha256=score_sources[suite],
            scoring_source_sha256=score_sources[suite],
            sampling_digest=sources[suite]["sampling_digest"],
            runner_sha256=RUNNER_SHA256,
            versions=tasks[0]["versions"],
            results=results,
            passed=all(r["passed"] for r in results),
        )
        suffix = "" if args.mode == "confirmation" else "-quick"
        output = args.output_dir / f"results-{suite}-analytic{suffix}.json"
        output.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        print(f"Evidence: {output}", flush=True)
        passed &= record["passed"]
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
