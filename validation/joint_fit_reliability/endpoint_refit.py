"""Refit the same saved endpoint that the legacy joint search rejected."""

import json
import time

import study

endpoint = json.loads((study.BASE / "endpoint-legacy.json").read_text())
_, alignment, options = study.data(30)
tree = study.toytree.tree(endpoint["tree"])
before = tree.write()
options["model"] = study.toytree.infer.NucleotideModel(
    "HKY85", kappa=endpoint["kappa"], base_frequencies=endpoint["frequencies"]
)
begin = time.perf_counter()
fit = study.toytree.infer.fit_sequence_tree(tree, alignment, **options)
row = study.summarize(fit, alignment)
row["seconds"] = time.perf_counter() - begin
assert tree.write() == before
(study.BASE / "endpoint-refit-current.json").write_text(json.dumps(row, indent=2))
