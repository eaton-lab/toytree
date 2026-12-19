"""Save 24 small recovery/stress cases independently of search outcomes."""

import hashlib
import json
import warnings
from pathlib import Path

import numpy as np

import toytree

base = Path(__file__).parent / "inputs"
base.mkdir(exist_ok=True)
frequency = [0.3, 0.2, 0.15, 0.35]
manifest = []
for ntips in (8, 16, 30):
    for scenario in (
        "distance_start",
        "short_missing",
        "distant_start",
        "misspecified",
    ):
        for seed in (17, 29):
            gamma = scenario in ("short_missing", "misspecified")
            family = "GTR" if gamma else "HKY85"
            parameters = dict(base_frequencies=frequency)
            if gamma:
                parameters["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
            else:
                parameters["kappa"] = 3
            model = toytree.infer.NucleotideModel(family, **parameters)
            mixture = (
                toytree.infer.SiteRateMixture.discrete_gamma(0.7) if gamma else None
            )
            truth = toytree.rtree.unittree(ntips, treeheight=0.3, seed=seed).unroot()
            sites = (
                500
                if scenario == "short_missing"
                else 2000
                if scenario == "distance_start"
                else 1000
            )
            alignment = truth.pcm.simulate_sequence_alignment(
                sites,
                model=model,
                rate_mixture=mixture,
                seed=seed + 100,
                return_type="alignment",
            )
            if scenario == "short_missing":
                data = alignment.to_numpy()
                data[np.random.default_rng(seed + 200).random(data.shape) < 0.1] = "N"
                alignment = toytree.Alignment(data, names=alignment.names)
            distances = toytree.infer.sequence_distance_matrix(alignment, model="TN93")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                start = toytree.infer.matrix_to_bionj(distances)
                start = toytree.infer.fit_distance_tree(start, distances)
            if scenario == "distant_start":
                start = toytree.rtree.unittree(
                    ntips, treeheight=0.3, seed=seed + 1000
                ).unroot()
            fitted_family = "GTR" if scenario == "short_missing" else "HKY85"
            starting = (
                parameters
                if fitted_family == family
                else dict(kappa=3, base_frequencies=frequency)
            )
            dataset = f"{scenario}-{ntips}-{seed}"
            fasta = base / (dataset + ".fasta")
            alignment.write(fasta, format="fasta")
            manifest.append(
                dict(
                    dataset=dataset,
                    scenario=scenario,
                    ntips=ntips,
                    nsites=sites,
                    seed=seed,
                    fasta=str(fasta),
                    sha256=hashlib.sha256(fasta.read_bytes()).hexdigest(),
                    model=fitted_family,
                    simulation_model=family,
                    generating_parameters=parameters,
                    starting_parameters=starting,
                    alpha=0.7 if fitted_family == "GTR" else None,
                    simulation_alpha=0.7 if gamma else None,
                    truth=truth.write(dist_formatter="%.17g", internal_labels=None),
                    start=start.write(dist_formatter="%.17g", internal_labels=None),
                    starting_rf=start.distance.get_treedist_rf(truth),
                )
            )
(base / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
print("Saved", len(manifest), "predeclared quality cases")
