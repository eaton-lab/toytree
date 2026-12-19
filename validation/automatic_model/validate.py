"""Reproduce a matched fixed-topology GTR+Gamma fit and small timing study."""

import json
import os
from pathlib import Path
import subprocess
import time
import platform

import numpy as np
import pandas as pd
import toytree
from toytree.infer.src.workflows._workflow_model import resolve_model

OUT = Path(__file__).resolve().parent
tree = toytree.tree("((a:.15,b:.2):.12,c:.25,d:.18);")
truth = toytree.infer.NucleotideModel(
    "GTR", base_frequencies=[0.3, 0.2, 0.2, 0.3], exchangeabilities=[1, 3, 1, 1, 4, 1]
)
data = tree.pcm.simulate_sequence_alignment(
    3000,
    model=truth,
    rate_mixture=toytree.infer.SiteRateMixture.discrete_gamma(0.8),
    seed=43,
    return_type="alignment",
)
pd.DataFrame(data.to_dict().items(), columns=["taxon", "sequence"]).to_csv(
    OUT / "alignment.csv", index=False
)
tree.write(str(OUT / "tree.nwk"))
subprocess.run(
    [
        "Rscript",
        str(OUT / "reference.R"),
        str(OUT / "alignment.csv"),
        str(OUT / "tree.nwk"),
        str(OUT / "reference.csv"),
        str(OUT / "versions.txt"),
    ],
    check=True,
)
model, mix, groups, alpha, _ = resolve_model("GTR+G")
start = time.perf_counter()
fit = toytree.infer.fit_sequence_tree(
    tree,
    data,
    model=model,
    rate_mixture=mix,
    fit_parameters=groups,
    fit_alpha=alpha,
    full=True,
    max_iter=2000,
    tol=1e-10,
)
elapsed = time.perf_counter() - start
ref = pd.read_csv(OUT / "reference.csv").iloc[0]
rm = toytree.infer.NucleotideModel(
    "GTR",
    base_frequencies=list(map(float, ref.bf.split(";"))),
    exchangeabilities=list(map(float, ref.rates.split(";"))),
)
score = toytree.infer.sequence_tree_loglikelihood(
    toytree.tree(ref.newick),
    data,
    model=rm,
    rate_mixture=toytree.infer.SiteRateMixture.discrete_gamma(ref.alpha),
)
record = dict(
    python=platform.python_version(),
    numpy=np.__version__,
    thread_settings={
        k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")
    },
    python_log_likelihood=fit["log_likelihood"],
    r_log_likelihood=ref.log_likelihood,
    r_rescored=score,
    python_alpha=fit["rate_mixture"].alpha,
    r_alpha=ref.alpha,
    elapsed=elapsed,
    python_newick=fit["tree"].write(),
    python_frequencies=fit["fitted_model"].base_frequencies.tolist(),
    python_rates=fit["fitted_model"].exchangeabilities.tolist(),
)
(OUT / "comparison.json").write_text(json.dumps(record, indent=2))
rows = []
for n in (4, 16):
    source = toytree.rtree.unittree(
        n, treeheight=0.15, seed=4
    ).pcm.simulate_sequence_alignment(
        500,
        model=toytree.infer.NucleotideModel("K80", kappa=3),
        seed=4,
        return_type="alignment",
    )
    for fixed in ("all", ()):
        for repeats in (0, 3):
            for trial in range(3):
                t = time.perf_counter()
                result = toytree.infer.infer_distance_tree(
                    source,
                    distance_method="likelihood",
                    model="K80",
                    fixed_parameters=fixed,
                    nreplicates=repeats,
                    seed=12,
                    full=True,
                )
                rows.append(
                    dict(
                        ntaxa=n,
                        nsites=500,
                        bootstrap_replicates=repeats,
                        fixed=fixed,
                        trial=trial,
                        seconds=time.perf_counter() - t,
                        rmse=result["diagnostics"]["rmse"],
                    )
                )
                (OUT / "timings.json").write_text(json.dumps(rows, indent=2))
print(json.dumps(record, indent=2))
