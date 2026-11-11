"""Simulation discovery records; no scientific imports or dynamic dispatch."""

COMMON = {"names": None, "randomize_labels": True, "seed": None}
SHAPE = {**COMMON, "randomize_labels": False, "treeheight": 1.0}
METHOD_INFO = {
    "random-topology": {
        "defaults": {**COMMON, "model": "yule"},
        "required": ["ntips"],
        "units": "unit ordinary edges; zero root stem",
        "restrictions": ["ntips >= 2", "model is yule or pda"],
    },
    **{
        name: {
            "defaults": dict(SHAPE),
            "required": ["ntips"],
            "units": "arbitrary time units scaled to treeheight",
            "restrictions": ["ntips >= 2", "treeheight is finite and positive"],
        }
        for name in ("unittree", "imbtree", "baltree")
    },
    "bd-process": {
        "defaults": {
            **COMMON,
            "birth_rate": 1.0,
            "death_rate": 0.0,
            "stop_time": None,
            "stop_ntips": None,
            "start": "stem",
            "condition_on_survival": True,
            "max_restarts": 1000,
            "max_events": 1000000,
        },
        "required": ["exactly one of stop_time and stop_ntips"],
        "units": "time; rates per lineage per time unit",
        "restrictions": [
            "finite nonnegative rates, not both zero",
            "stop_time > 0; stop_ntips >= initial lineage count",
            "explicit names require stop_ntips",
            "no reconstructed tree after extinction; use --complete",
        ],
        "generated_features": {
            "extant": "Boolean node status",
            "extinct": "Boolean node status",
        },
        "api_output": (
            "BirthDeathProcessResult containing complete and reconstructed "
            "trees and statistics"
        ),
    },
    "bd-conditioned": {
        "defaults": {
            **COMMON,
            "birth_rate": 1.0,
            "death_rate": 0.0,
            "crown_age": None,
            "origin_age": None,
        },
        "required": ["ntips", "exactly one of crown_age and origin_age"],
        "units": "time; origin conditioning retains a root stem",
        "restrictions": [
            "ntips >= 2",
            "birth_rate > 0; 0 <= death_rate <= birth_rate",
            "finite positive conditioning age",
            "complete extant sampling",
        ],
        "generated_features": {
            "origin_age": "node value on root; null under crown conditioning"
        },
    },
    "coalescent-tree": {
        "defaults": {**COMMON, "Ne": 100.0, "ploidy": 2.0},
        "required": ["nsample"],
        "units": "generations; Ne in individuals",
        "restrictions": ["nsample >= 2", "finite positive Ne and ploidy"],
    },
    "simulate-branch-rates": {
        "defaults": {
            "mean_rate": 1.0,
            "sigma": None,
            "seed": None,
            "category_rates": None,
            "category_weights": None,
            "prefix": None,
            "overwrite_features": False,
        },
        "required": ["input tree (file or stdin)", "model"],
        "units": "input durations converted to expected substitutions",
        "restrictions": [
            "strict and discrete reject sigma",
            "lognormal models require finite nonnegative sigma",
            "discrete requires positive category rates and mean_rate=1",
            "category weights follow rates and sum to one (tolerance 1e-8)",
            "category arguments are exclusive to discrete",
            "generated namespace must be vacant unless overwrite is explicit",
            "root before simulation; later rooting does not recompute annotations",
        ],
        "generated_features": {
            "time": "edge: original duration",
            "rate": "edge: effective rate",
            "expected_substitutions": "edge: converted length at simulation time",
            "start_rate": "edge: autocorrelated endpoint in original direction",
            "end_rate": "edge: autocorrelated endpoint in original direction",
            "rate_category": "edge: discrete categorical integer in supplied order",
        },
        "root_stem": (
            "convert a positive stem; zero stem uses mean rate " "and no category draw"
        ),
        "collisions": (
            "reserve all six names with optional PREFIX_; "
            "explicit overwrite replaces the whole namespace"
        ),
    },
}


def method_record(name):
    """Return the portable discovery contract shared by list and schema."""
    from ._rtree_cli import FUNCTIONS, METHOD_GROUPS

    summary = next(group[name] for group in METHOD_GROUPS.values() if name in group)
    return {
        "method": name,
        "function": FUNCTIONS[name],
        "description": summary,
        "output": "metadata-preserving Newick",
        "root_stem": {
            "bd-process": (
                "complete history retains the origin node; reconstructed trees "
                "can retain a collapsed origin path as a stem"
            ),
            "bd-conditioned": (
                "zero for crown conditioning; " "origin minus crown age otherwise"
            ),
        }.get(name, "zero root stem"),
        **METHOD_INFO[name],
    }
