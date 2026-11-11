"""Capture and replay supported checkpoints across the PCM package relocation.

Run capture against the original checkout before moving source files, then
verify against the updated checkout. Pickles must be trusted local artifacts.
"""

import argparse
import importlib
import json
import runpy
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

import toytree


def threshold(root, mode):
    tree = toytree.tree("((a:.4,b:.5)i:.2,c:1)r;")
    data = pd.Series({"a": 0, "b": 1, "c": 2})
    for model in ("BM", "OU"):
        for sampler in ("gibbs", "blocked"):
            name = f"{model}-{sampler}"
            config = dict(model=model, sampler=sampler, nchains=2, burnin=20, seed=371)
            call = lambda **kw: tree.pcm.fit_discrete_threshold_mcmc(
                data, 3, **dict(config, **kw)
            )
            path = root / name
            if mode == "capture":
                fit = call(nsteps=110)
                arrays = {
                    key: getattr(fit, key)
                    for key in (
                        "group_liability_draws",
                        "threshold_draws",
                        "sample_steps",
                    )
                }
                if model == "OU":
                    arrays["process_draws"] = fit.process_draws
                np.savez(root / f"{name}.npz", **arrays)
                call(nsteps=70, storage_path=path, checkpoint_interval=11)
            else:
                dest = root / f"{name}-resumed"
                shutil.copytree(path, dest, dirs_exist_ok=True)
                fit = call(
                    nsteps=110, storage_path=dest, resume=True, seed=None, njobs=2
                )
                with np.load(root / f"{name}.npz") as expected:
                    for key in expected.files:
                        np.testing.assert_array_equal(getattr(fit, key), expected[key])
                assert fit.complete
            print(mode, name, flush=True)


def nonlinear(root, mode):
    module = importlib.import_module(toytree.pcm.pgls_nonlinear_hierarchical.__module__)
    if mode == "capture":
        (root / "nonlinear-source-hashes.json").write_text(
            json.dumps(module._source_hashes(), indent=2)
        )
        test = runpy.run_path("tests/pcm/test_pgls_nonlinear.py")
        _, _, _, (tree, obs, spec, errors, fixed) = test["latent_fixture"](
            known=True, fixed=True
        )
    for shape in ("linear", "step", "sigmoid"):
        path = root / f"{shape}.pkl"
        if mode == "capture":
            kw = dict(
                assay_spec=spec,
                error_cov=errors,
                fixed=fixed,
                shape=shape,
                cutoff_bounds=(-2, 2),
                lambda_=0.5,
                num_chains=2,
                warmup_steps=3,
                seed=15,
            )
            fit = toytree.pcm.pgls_nonlinear_hierarchical(
                tree, ["y", "z"], "x", obs, num_samples=6, **kw
            )
            assert fit.complete, fit.failures
            fit.save_checkpoint(path)
            full = toytree.pcm.pgls_nonlinear_hierarchical(
                tree, ["y", "z"], "x", obs, num_samples=10, **kw
            )
            assert full.complete, full.failures
            np.savez(root / f"{shape}.npz", **full.draws)
        else:
            resumed = root / f"{shape}-resumed.pkl"
            shutil.copyfile(path, resumed)
            fit = toytree.pcm.resume_pgls_nonlinear(resumed, num_samples=4)
            assert fit.complete, fit.failures
            with np.load(root / f"{shape}.npz") as expected:
                for key in expected.files:
                    np.testing.assert_array_equal(fit.draws[key], expected[key])
        print(mode, shape, flush=True)

    if mode == "capture":
        # Save a genuinely interrupted legacy sweep as well as clean extensions.
        original_sweep = module.LatentCurveSampler.sweep
        calls = 0

        def interrupted(self, current, rng):
            nonlocal calls
            calls += 1
            value = original_sweep(self, current, rng)
            if calls == 7:
                raise RuntimeError(
                    "captured interruption after consuming a random draw"
                )
            return value

        module.LatentCurveSampler.sweep = interrupted
        try:
            fit = toytree.pcm.pgls_nonlinear_hierarchical(
                tree,
                ["y", "z"],
                "x",
                obs,
                num_samples=10,
                **dict(kw, shape="step"),
            )
            assert not fit.complete
            fit.save_checkpoint(root / "interrupted-step.pkl")
        finally:
            module.LatentCurveSampler.sweep = original_sweep
    else:
        # This state was interrupted in the original implementation after RNG
        # consumption. Both supported entry points must replay that sweep.
        test = runpy.run_path("tests/pcm/test_pgls_nonlinear.py")
        _, _, _, (tree, obs, spec, errors, fixed) = test["latent_fixture"](
            known=True, fixed=True
        )
        for entry in ("resume", "fit"):
            path = root / f"interrupted-{entry}-resumed.pkl"
            shutil.copyfile(root / "interrupted-step.pkl", path)
            if entry == "resume":
                fit = toytree.pcm.resume_pgls_nonlinear(path)
            else:
                fit = toytree.pcm.pgls_nonlinear_hierarchical(
                    tree,
                    ["y", "z"],
                    "x",
                    obs,
                    assay_spec=spec,
                    error_cov=errors,
                    fixed=fixed,
                    shape="step",
                    cutoff_bounds=(-2, 2),
                    lambda_=0.5,
                    num_chains=2,
                    warmup_steps=3,
                    seed=15,
                    num_samples=10,
                    checkpoint_path=path,
                    resume=True,
                )
            assert fit.complete, fit.failures
            assert "captured interruption" in fit.failures.iloc[0]["error"]
            with np.load(root / "step.npz") as expected:
                for key in expected.files:
                    np.testing.assert_array_equal(fit.draws[key], expected[key])
            print(mode, "interrupted", entry, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("capture", "verify"))
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    args.root.mkdir(parents=True, exist_ok=True)
    threshold(args.root, args.mode)
    nonlinear(args.root, args.mode)
