"""Regenerate independent multi-gap posterior references at increasing resolutions."""

import json
from pathlib import Path

from validation.pcm_inference.compare_threshold_samplers import clean
from validation.pcm_inference.threshold_multigap_reference import (
    CASES,
    star_multigap_moments,
)


def main():
    """Integrate the same target at orders 32, 48, and 64 without MCMC."""
    records = []
    for case in CASES:
        args = {key: value for key, value in case.items() if key != "name"}
        calculations = [star_multigap_moments(**args, order=o) for o in (32, 48, 64)]
        previous, last = calculations[-2:]
        difference = max(
            abs(last["means"][k] - previous["means"][k]) for k in last["means"]
        )
        records.append(
            dict(case=case, calculations=calculations, max_mean_difference=difference)
        )
        print(case["name"], "maximum final mean change", difference, flush=True)
    path = Path(__file__).with_name("fixtures") / "threshold_multigap_quadrature.json"
    path.write_text(json.dumps(clean(records), indent=2) + "\n")


if __name__ == "__main__":
    main()
