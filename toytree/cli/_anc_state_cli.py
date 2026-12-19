"""Lightweight ancestral reconstruction registry, help, and schemas."""

import argparse
import json
from pathlib import Path
from textwrap import wrap

from ._nested_cli import MethodAction, add_help_option, help_kwargs
from .subparsers import SINGLE_TREE_INPUT_HELP


def field(
    kind="str",
    default=None,
    *,
    required=False,
    choices=None,
    nargs=None,
    help="",
    short=None,
):
    """Describe one CLI input without importing its scientific implementation."""
    return dict(
        type=kind,
        default=default,
        required=required,
        choices=choices,
        nargs=nargs,
        help=help,
        short=short,
    )


FEATURE = field(
    required=True,
    short="-f",
    help="observed trait feature; import tables with load-data",
)
NSTATES = field(
    "int",
    required=True,
    short="-n",
    help="total states, including declared but unobserved categories",
)
LABELS = field(
    nargs="+", help="state order; retain the feature's declared string or integer type"
)
STARTS = dict(
    nstarts=field("int", 10, help="optimization starts"),
    max_iter=field("int", 1000, help="maximum optimizer iterations"),
    seed=field("int", help="random seed"),
)
ROOT_PRIOR = field(
    nargs="+",
    help=(
        "probability vector in state order; stationary is also "
        "supported by hidden/correlated CTMC"
    ),
)


def _model(values, default):
    return field(
        default=default, choices=values.split(), short="-m", help="evolutionary model"
    )


def _bounds(default):
    return field("float", default, nargs=2, help="lower and upper parameter bounds")


METHODS = {
    "conjunctive": dict(
        api="infer_ancestral_states_discrete_conjunctive",
        summary="label ancestors only when all descendant tips share a state",
        details=(
            "Propagate unanimous categorical tip states toward the current root.\n"
            "Mixed states or any missing descendant tip leave an ancestor unlabeled.\n"
            "Existing internal observations are ignored; branch lengths are unused.\n"
            "Use these labels to define homogeneous clades for branch-group analyses.\n"
            "This deterministic rule provides no fitted model or probabilities.\n"
            "For HyPhy tags, pipe to io -x --write-single-feature {trait}_anc.\n"
            "Mixed/missing states remain untagged in the exported tree."
        ),
        outputs=["anc"],
        fields=dict(
            feature=FEATURE,
            state_labels=LABELS,
            unlabeled_state=field(
                help="replacement for unassigned outputs, including missing tips; "
                "matches state-label dtype; default is null",
            ),
        ),
    ),
    "ctmc": dict(
        api="infer_ancestral_states_discrete_ctmc",
        summary="reconstruct discrete states under a CTMC",
        details=(
            "Use a categorical feature to infer ancestral states "
            "and posterior probabilities.\n"
            "Missing states and known internal observations are supported."
        ),
        outputs=["anc", "anc_posterior"],
        fields=dict(
            feature=FEATURE,
            nstates=NSTATES,
            model=_model("ER SYM ARD", "ER"),
            state_labels=LABELS,
            root_prior=ROOT_PRIOR,
        ),
    ),
    "hidden-ctmc": dict(
        api="infer_ancestral_states_discrete_hidden_ctmc",
        summary="reconstruct discrete states with hidden rate classes",
        details=(
            "Allow unobserved rate classes to modulate evolution "
            "of a categorical trait.\n"
            "Infer observed states, hidden classes, and their joint probabilities.\n"
            "Joint posterior components use observed-major, hidden-minor order."
        ),
        outputs=["anc", "anc_posterior", "hidden_posterior", "joint_posterior"],
        fields=dict(
            feature=FEATURE,
            nstates=NSTATES,
            model=_model("ER SYM ARD", "ER"),
            state_labels=LABELS,
            nhidden=field("int", 2, help="number of hidden classes"),
            hidden_model=_model("ER SYM ARD", "SYM") | {"short": None},
            hidden_names=field(nargs="+", help="ordered names of hidden classes"),
            root_prior=ROOT_PRIOR,
            bounds_rates=_bounds(None),
            **STARTS,
        ),
    ),
    "correlated-ctmc": dict(
        api="infer_ancestral_states_discrete_correlated_ctmc",
        summary="reconstruct two correlated binary characters",
        details=(
            "Use two binary features to compare dependent or independent evolution.\n"
            "Each trait has two declared states; reconstructed states and marginal\n"
            "probabilities are saved on the tree."
        ),
        outputs=["anc", "anc_posterior"],
        fields=dict(
            features=field(
                required=True,
                nargs=2,
                help="two binary trait features, in compound-state order",
            ),
            model=_model("dependent independent", "dependent"),
            root_prior=ROOT_PRIOR,
            bounds_rates=_bounds(None),
            **STARTS,
        ),
    ),
    "threshold": dict(
        api="infer_ancestral_states_discrete_threshold",
        summary="reconstruct ordered states and latent liabilities with MCMC",
        details=(
            "Model ordered categories as thresholds on a latent BM or OU liability.\n"
            "Declare category order in feature metadata or with --state-labels.\n"
            "Infer states, probabilities, and liability means and credible intervals.\n"
            "MCSE measures simulation error in probabilities, "
            "not biological uncertainty."
        ),
        outputs=[
            "anc",
            "anc_posterior",
            "anc_mcse",
            "liability_mean",
            "liability_lower",
            "liability_upper",
        ],
        fields=dict(
            feature=FEATURE,
            nstates=NSTATES,
            model=_model("BM OU", "BM"),
            state_labels=LABELS,
            thresholds=field(
                "float",
                nargs="+",
                help="fixed increasing cut points; first must be zero",
            ),
            root_state=field("float", help="fixed root liability, not a category"),
            root_model=field(
                choices=["prior", "optimum"],
                help="root convention; default follows the model",
            ),
            alpha=field("float", help="fixed OU attraction"),
            optimum=field("float", help="fixed shared OU optimum"),
            regime=field(help="incoming-edge regime feature"),
            nchains=field("int", 4, help="independent chains"),
            nsteps=field("int", 10000, help="total sweeps per chain, including burnin"),
            burnin=field("int", 2000, help="discarded initial sweeps"),
            thin=field(
                "int",
                1,
                help="retained draw interval; thinning does not reduce computation",
            ),
            seed=field("int", help="seed for a new run; omit when resuming"),
            njobs=field("int", 1, help="parallel workers"),
            storage_path=field(
                "path", help="raw draws/checkpoints directory; separate from results"
            ),
            checkpoint_interval=field(
                "int", 1000, help="sweeps between durable checkpoints"
            ),
            resume=field(
                "bool",
                False,
                help="resume --storage-path with matching settings and no seed",
            ),
            sampler=field(
                default="gibbs", choices=["gibbs", "blocked"], help="MCMC sampler"
            ),
            max_steps=field(
                "int",
                help="total sweep cap for diagnostic extensions; requires storage",
            ),
            extension_steps=field("int", help="sweeps per diagnostic extension"),
            max_probability_mcse=field(
                "float", help="requested probability MCSE ceiling"
            ),
            probability_method=field(
                default="conditional",
                choices=["conditional", "indicator"],
                help="posterior probability estimator",
            ),
        ),
    ),
    "continuous": dict(
        api="infer_ancestral_states_continuous_ml",
        summary="reconstruct a continuous trait under BM, OU, or EB",
        details=(
            "Use complete finite tip observations to estimate ancestral means and\n"
            "variances under Brownian motion, Ornstein-Uhlenbeck, "
            "or early-burst models.\n"
            "Reconstruction variances condition on the fitted model parameters."
        ),
        outputs=["anc", "anc_var"],
        fields=dict(
            feature=FEATURE,
            model=_model("BM OU EB", "BM"),
            bounds_alpha=_bounds([1e-12, 20.0]),
            bounds_r=_bounds([-20.0, 20.0]),
        ),
    ),
    "continuous-regime": dict(
        api="infer_ancestral_states_continuous_regime_ml",
        summary="reconstruct a continuous trait with known edge regimes",
        details=(
            "Fit BM or OU parameters across supplied edge regimes and reconstruct\n"
            "ancestral means and variances. Requires complete tip observations and\n"
            "incoming-edge regimes; OU also requires a root regime."
        ),
        outputs=["anc", "anc_var"],
        fields=dict(
            feature=FEATURE,
            regime=field(required=True, help="incoming-edge regime feature"),
            model=_model("BM OU", "BM"),
            shared=field(
                nargs="*",
                choices=["sigma2", "alpha", "optimum"],
                help="shared parameters; omitted uses model defaults",
            ),
            root_state=field("float", help="fixed root value"),
            y_stderr=field(help="tip observation standard-error feature"),
            bounds_alpha=_bounds([0.0, 20.0]),
            **STARTS,
        ),
    ),
    "multivariate-continuous": dict(
        api="infer_ancestral_states_multivariate_continuous_ml",
        summary="jointly reconstruct multiple continuous traits",
        details=(
            "Fit a multivariate BM or OU model to complete tip observations.\n"
            "Reconstruct each trait's mean and variance while accounting for\n"
            "covariance among traits."
        ),
        outputs=["anc", "anc_var"],
        fields=dict(
            features=field(
                required=True, nargs="+", help="ordered continuous trait features"
            ),
            model=_model("BM OU", "BM"),
            root_states=field(
                "float", nargs="+", help="fixed root values in feature order"
            ),
            selection=field(
                default="scalar",
                choices=["scalar", "diagonal"],
                help="OU selection structure",
            ),
            bounds_alpha=_bounds([0.0, 20.0]),
            **STARTS,
        ),
    ),
    "pic": dict(
        api="get_ancestral_states_pic",
        summary="reconstruct a continuous trait using independent contrasts",
        details=(
            "Use complete continuous tip observations and branch lengths to\n"
            "reconstruct ancestral values by phylogenetic independent contrasts.\n"
            "This method returns point reconstructions "
            "without a fitted model or intervals."
        ),
        outputs=["anc"],
        fields=dict(
            feature=FEATURE,
            epsilon=field(
                "float", 1e-12, help="minimum branch length used by contrasts"
            ),
        ),
    ),
    "pgls": dict(
        api="infer_node_states_pgls",
        summary="predict node responses conditional on phylogenetic regression",
        details=(
            "Fit a phylogenetic regression using response "
            "and predictor tree features.\n"
            "Predict node response means and variances conditional on the regression;\n"
            "missing internal predictors can trigger residual-only fallback."
        ),
        outputs=["anc", "anc_var"],
        fields=dict(
            formula=field(required=True, help="quoted Patsy formula, e.g. 'Y ~ X'"),
            lambda_=field("float", help="fixed Pagel lambda; omitted estimates it"),
            y_stderr=field(help="observation standard-error feature"),
            use_internal_node_predictors=field(
                "bool", True, help="use available internal predictors"
            ),
            warn_on_missing_predictors=field(
                "bool", True, help="warn about predictor fallback"
            ),
            epsilon=field("float", 1e-12, help="minimum branch length"),
        ),
    ),
}

_RESULTS_HELP = {
    "conjunctive": (
        "--results-dir saves the labeling table, annotated tree, and typed JSON."
    ),
    "ctmc": (
        "--results-dir saves posterior tables, the rate matrix, root prior, "
        "and fit statistics."
    ),
    "hidden-ctmc": (
        "--results-dir saves state ordering, rates, posterior tables, "
        "and fit diagnostics."
    ),
    "correlated-ctmc": (
        "--results-dir saves joint probabilities, rates, and a model parameter table."
    ),
    "threshold": (
        "--results-dir saves parameter summaries and chain/probability diagnostics.\n"
        "--storage-path separately retains raw draws and resumable checkpoints."
    ),
    "continuous": (
        "--results-dir saves reconstruction tables, fitted parameters, "
        "and fit diagnostics."
    ),
    "continuous-regime": (
        "--results-dir saves reconstruction tables, regime parameters, "
        "and fit diagnostics."
    ),
    "multivariate-continuous": (
        "--results-dir saves full node covariance matrices and fitted model matrices."
    ),
    "pic": (
        "--results-dir saves the reconstruction table, annotated tree, and typed JSON."
    ),
    "pgls": "--results-dir saves regression results and node prediction diagnostics.",
}


COMMON = dict(
    input=field(help=SINGLE_TREE_INPUT_HELP, short="-i"),
    output=field(
        "path", help="tree output path; '-' or omitted writes to stdout", short="-o"
    ),
    internal_labels=field(
        help="parse internal newick labels as this feature (overrides auto-detect)",
        short="-I",
    ),
    results_dir=field(
        "path", help="new or empty directory for tree, typed JSON, and TSV results"
    ),
    stats=field("bool", False, help="print a concise result summary to stderr"),
    prefix=field(
        short="-p",
        help="prepend str_ to generated names; letter first, then letters/digits/_",
    ),
    overwrite_features=field(
        "bool", False, help="replace existing reconstructed features intentionally"
    ),
)


# These contracts describe existing public configurations, not additional CLI models.
UNCERTAINTY = {
    "conjunctive": "deterministic labels; no fitted model or uncertainty",
    "ctmc": "posterior state probabilities conditional on fitted rates",
    "hidden-ctmc": (
        "observed, hidden and joint posterior probabilities conditional on "
        "fitted rates"
    ),
    "correlated-ctmc": (
        "marginal and joint posterior probabilities; not a test of "
        "correlated evolution"
    ),
    "threshold": (
        "posterior probabilities and liability credible intervals; "
        "probability MCSE is simulation error"
    ),
    "continuous": "conditional variance excluding fitted-parameter uncertainty",
    "continuous-regime": "conditional variance excluding fitted-parameter uncertainty",
    "multivariate-continuous": (
        "conditional covariance excluding fitted-parameter uncertainty"
    ),
    "pic": "point reconstruction; no model fit or intervals",
    "pgls": "conditional response variance; predictor fallback is recorded",
}
METHOD_CONSTRAINTS = {
    "conjunctive": [
        "internal observations ignored",
        "missing or mixed descendant tips leave ancestors unassigned",
    ],
    "ctmc": [
        "nstates >= 2",
        "root-prior: nstates nonnegative probabilities summing to one",
    ],
    "hidden-ctmc": [
        "nstates >= 2",
        "root-prior: stationary or nstates*nhidden probabilities",
        "hidden-names length = nhidden",
    ],
    "correlated-ctmc": [
        "two distinct binary features",
        "root-prior: stationary or four probabilities",
    ],
    "threshold": [
        "nstates >= 2; nchains >= 2",
        "0 <= burnin < nsteps; at least 20 retained draws per chain",
        "alpha, optimum, regime and root-model optimum require OU",
        "root-state and root-model are exclusive",
        "thresholds: nstates-1 increasing finite values starting at zero",
        "resume requires storage-path and no seed",
        "max-steps requires storage-path and must be >= nsteps",
        "extension-steps and max-probability-mcse require max-steps",
        "0 < max-probability-mcse < 0.5",
        (
            "incomplete chains cannot produce a tree; completed diagnostic "
            "warnings remain visible"
        ),
    ],
    "continuous": ["complete finite tip observations"],
    "continuous-regime": [
        "complete finite tips and supplied regimes",
        "BM shared: none or sigma2",
        "OU shared: sigma2 and alpha, optionally optimum",
        "OU requires a root regime",
    ],
    "multivariate-continuous": [
        "distinct traits; complete finite tip observations",
        "root-states length = number of features",
        "OU selection scalar or diagonal",
    ],
    "pic": ["complete finite tips and unique tip names", "epsilon > 0"],
    "pgls": [
        "unique tip names",
        "formula response resolved before output collision checks",
        "epsilon > 0; lambda >= 0 with tree-dependent upper bound",
        "missing internal predictors may invoke residual-only fallback",
    ],
}
RESULT_TABLES = {
    "conjunctive": [],
    "ctmc": ["probabilities.tsv", "qmatrix.tsv", "fit-summary.tsv"],
    "hidden-ctmc": [
        "probabilities.tsv",
        "qmatrix.tsv",
        "optimizer-starts.tsv",
        "fit-summary.tsv",
    ],
    "correlated-ctmc": [
        "probabilities.tsv",
        "joint-posterior.tsv",
        "parameters.tsv",
        "qmatrix.tsv",
        "optimizer-starts.tsv",
    ],
    "threshold": [
        "probabilities.tsv",
        "probability-diagnostics.tsv",
        "chain-diagnostics.tsv",
        "summary.tsv",
        "run-history.tsv",
    ],
    "continuous": ["parameters.tsv", "fit-summary.tsv"],
    "continuous-regime": ["parameters.tsv", "optimizer-starts.tsv", "fit-summary.tsv"],
    "multivariate-continuous": [
        "node-covariance.tsv",
        "R.tsv",
        "A.tsv",
        "correlation.tsv",
        "optimizer-starts.tsv",
    ],
    "pic": [],
    "pgls": ["coefficients.tsv", "vcov.tsv", "parameters.tsv", "fit-summary.tsv"],
}


def method_schema(method):
    """Return a JSON-discoverable CLI contract, with no scientific imports."""
    entry = METHODS[method]
    return dict(
        kind="toytree.anc-state.command",
        schema_version=1,
        method=method,
        api=entry["api"],
        description=entry["summary"],
        arguments={
            key.rstrip("_").replace("_", "-"): spec
            for key, spec in (COMMON | entry["fields"]).items()
        },
        output_suffixes=entry["outputs"],
        output_contract={
            "names": "{prefix_}{response}_suffix"
            if method == "pgls"
            else "{prefix_}{trait}_suffix",
            "association": "node",
            "collisions": (
                "attributes and metadata declarations; use prefix or "
                "overwrite-features"
            ),
            "overwrite": (
                "replace generated values and metadata; preserve other features"
            ),
            "state_order": (
                "explicit labels retain declared dtype; otherwise use feature "
                "metadata"
            ),
            "uncertainty": UNCERTAINTY[method],
            "unassigned": "null unless unlabeled-state is supplied"
            if method == "conjunctive"
            else None,
        },
        constraints={
            "positive_integers": [
                key.replace("_", "-")
                for key in entry["fields"]
                if key
                in {
                    "nstates",
                    "nhidden",
                    "nstarts",
                    "max_iter",
                    "njobs",
                    "checkpoint_interval",
                    "nsteps",
                    "thin",
                }
            ],
            "prefix_pattern": "[A-Za-z][A-Za-z0-9_]*",
            "model_specific": {
                key.replace("_", "-"): model
                for key, model in {
                    "bounds_alpha": "OU",
                    "bounds_r": "EB",
                    "selection": "OU",
                }.items()
                if key in entry["fields"]
            },
            "contextual_defaults": (
                "omitted model-specific controls retain Python defaults; explicit "
                "irrelevant controls fail"
            ),
            "method": METHOD_CONSTRAINTS.get(method, []),
        },
        publication={
            "stdout": "annotated tree only; -o - is stdout; diagnostics on stderr",
            "results_dir": (
                "new or empty, separate from input, output, and checkpoint storage"
            ),
            "atomicity": (
                "serialize and stage before publication; per-file replacement, "
                "bundle rollback on tree publication failure"
            ),
        },
        tree_output="metadata-preserving Newick",
        results=["tree.nwk", "results.json", "nodes.tsv"],
        optional_result_tables=RESULT_TABLES[method],
    )


class SchemaAction(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        print(json.dumps(method_schema(parser.get_default("method")), indent=2))
        parser.exit()


class ExplicitAction(argparse.Action):
    """Remember supplied controls while retaining contextual Python defaults."""

    def __call__(self, parser, namespace, values, option_string=None):
        namespace._explicit = {*getattr(namespace, "_explicit", ()), self.dest}
        setattr(namespace, self.dest, values)


def show_help(args):
    if args.json and not args.list:
        raise ValueError("--json requires --list")
    if args.list:
        if args.json:
            print(
                json.dumps(
                    [
                        dict(
                            method=name,
                            description=spec["summary"],
                            api=spec["api"],
                            uncertainty=UNCERTAINTY[name],
                        )
                        for name, spec in METHODS.items()
                    ],
                    indent=2,
                )
            )
        else:
            for name, spec in METHODS.items():
                print(f"{name:25s} {spec['summary']}")
    else:
        args._anc_parser.print_help()


def _add(group, name, spec):
    flags = ["--" + name.rstrip("_").replace("_", "-")]
    if spec["short"]:
        flags.insert(0, spec["short"])
    kwargs = dict(
        dest=name, default=spec["default"], help=spec["help"], required=spec["required"]
    )
    if spec["default"] is not None and spec["type"] != "bool":
        default = spec["default"]
        if isinstance(default, (tuple, list)):
            default = ", ".join(map(str, default))
        kwargs["help"] += f" [{default}]"
    if name in {"bounds_alpha", "bounds_r", "selection"}:
        model = "EB" if name == "bounds_r" else "OU"
        kwargs["help"] += f"; requires --model {model} when supplied"
    if spec["type"] == "bool":
        kwargs["action"] = (
            argparse.BooleanOptionalAction if spec["default"] else "store_true"
        )
    else:
        kwargs.update(
            action=ExplicitAction,
            type={"str": str, "int": int, "float": float, "path": Path}[spec["type"]],
            metavar={"str": "str", "path": "path"}.get(spec["type"], spec["type"]),
        )
        if name == "input":
            kwargs["metavar"] = "path"
        if spec["choices"] is not None:
            kwargs["choices"] = spec["choices"]
            kwargs["help"] += " (" + "|".join(spec["choices"]) + ")"
        if spec["nargs"] is not None:
            kwargs["nargs"] = spec["nargs"]
    group.add_argument(*flags, **kwargs)


def get_parser_anc_state(parent=None):
    kwargs = help_kwargs(
        "anc-state",
        "reconstruct ancestral states using a selected method",
        [
            "Infer ancestral traits from observed tree features using discrete,",
            "continuous, threshold, contrast, or regression models.",
            "Return metadata-preserving Newick with reconstruction features; pipe",
            "to get-data to inspect them or draw to label or color the tree.",
            "--results-dir also saves the tree, typed JSON, "
            "and method-specific tables.",
        ],
        [
            "toytree anc-state --list --json",
            "toytree anc-state ctmc --help",
            (
                "toytree anc-state continuous -i TREE.nwk --feature X "
                "--results-dir results/bm"
            ),
        ],
    )
    kwargs["usage"] = "anc-state method [options]"
    parser = (
        parent.add_parser(
            "anc-state",
            help="reconstruct ancestral states using a selected method",
            **kwargs,
        )
        if parent
        else argparse.ArgumentParser(**kwargs)
    )
    parser.set_defaults(
        _handler="toytree.cli._anc_state_cli:show_help", _anc_parser=parser
    )
    discovery = parser.add_argument_group("Discovery")
    discovery.add_argument(
        "--list", action="store_true", help="list reconstruction methods"
    )
    discovery.add_argument("--json", action="store_true", help="write --list as JSON")
    methods = parser.add_subparsers(
        dest="method", title="Methods", metavar="method", action=MethodAction
    )
    for name, spec in METHODS.items():
        selector = (
            "--formula 'Y ~ X'"
            if name == "pgls"
            else "--features X Y"
            if "features" in spec["fields"]
            else "--feature X"
        )
        if "nstates" in spec["fields"]:
            selector += " --nstates 2"
        if name == "continuous-regime":
            selector += " --regime group"
        example = f"toytree anc-state {name} -i TREE.nwk {selector}"
        examples = [
            example + " --results-dir results/" + name + " -o ANCESTRAL.nwk",
            example
            + " | toytree get-data -f "
            + ("Y_anc" if name == "pgls" else "X_anc"),
        ]
        if name == "conjunctive":
            examples.append(
                "toytree anc-state conjunctive -i TREE.nwk --feature habitat \\\n"
                "  | toytree io -x --write-single-feature habitat_anc -o HYPHY.nwk"
            )
        label = "response" if name == "pgls" else "trait"
        features = ", ".join("{" + label + "}_" + suffix for suffix in spec["outputs"])
        detail = [
            *spec["details"].splitlines(),
            "Return metadata-preserving Newick with these generated features:",
            *wrap(features + ".", width=80),
            *_RESULTS_HELP[name].splitlines(),
            "Pipe to get-data to inspect values or draw to display reconstructions.",
            (
                "Use -p to retain multiple reconstructions; existing outputs are "
                "protected."
            ),
        ]
        p = methods.add_parser(
            name,
            help=spec["summary"],
            **help_kwargs(
                f"anc-state {name}",
                spec["summary"],
                detail,
                examples,
            ),
        )
        p.set_defaults(_handler="toytree.cli.cli_anc_state:run_anc_state", method=name)
        io = p.add_argument_group("Input / Output")
        reporting = p.add_argument_group("Results / Feature names")
        for key, value in COMMON.items():
            _add(
                io if key in {"input", "output", "internal_labels"} else reporting,
                key,
                value,
            )
        model = p.add_argument_group("Model / Data")
        fitting = p.add_argument_group("Fitting / Sampling")
        storage = (
            p.add_argument_group("Storage / Continuation")
            if name == "threshold"
            else fitting
        )
        for key, value in spec["fields"].items():
            group = (
                storage
                if key
                in {
                    "storage_path",
                    "checkpoint_interval",
                    "resume",
                    "max_steps",
                    "extension_steps",
                    "max_probability_mcse",
                }
                else fitting
                if key
                in {
                    "nstarts",
                    "max_iter",
                    "seed",
                    "nchains",
                    "nsteps",
                    "burnin",
                    "thin",
                    "njobs",
                    "sampler",
                }
                or key.startswith("bounds_")
                else model
            )
            _add(group, key, value)
        p.add_argument_group("Discovery").add_argument(
            "--schema",
            action=SchemaAction,
            nargs=0,
            help="print this method's input and output contract",
        )
        add_help_option(p)
    add_help_option(parser)
    return parser
