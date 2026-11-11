"""Serializable figure instructions and their single rendering executor."""

import json
import sys
import tempfile
from copy import deepcopy
from pathlib import Path

from ._figure_registry import (
    ANNOTATIONS,
    DRAW_FIELDS,
    annotation_discovery,
    annotation_schema,
    check,
    figure_schema,
    validate_annotation_arguments,
)
from ._figure_validation import parse_style, validate_draw_arguments, validate_style
from ._publication import publish
from ._subparser_helpers import _scalar_or_list


def _style(values, option):
    """Parse numeric CSS values without requiring explicit pixel units."""
    return parse_style(values, option)


def _json_text(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2) + "\n"


def _spec_destination(output):
    """Reject invalid JSON destinations before consuming specification input."""
    if output is None or str(output) == "-":
        return
    if not str(output):
        raise ValueError("-o/--output requires a nonempty file path")
    destination = Path(output)
    if destination.is_dir():
        raise ValueError("-o/--output must be a file, not a directory")
    if not destination.parent.is_dir():
        raise ValueError("output directory does not exist")


def write_spec(spec, output=None):
    """Validate and publish a figure specification as JSON."""
    validate_spec(spec)
    payload = _json_text(spec)
    publish(payload, output)


def read_spec(source):
    """Read UTF-8 figure JSON with useful input and syntax diagnostics."""
    from toytree.io.src.trees._schema import _invalid_constant, _unique_pairs

    if source is None or str(source) == "-":
        if sys.stdin.isatty():
            raise ValueError(
                "no figure specification provided; use -i FILE or pipe draw --spec"
            )
        text = sys.stdin.read()
        location = "stdin"
    else:
        location = str(source)
        try:
            text = Path(source).read_text(encoding="utf-8")
        except (OSError, UnicodeError) as exc:
            raise ValueError(
                f"Cannot read figure specification {location!r}: {exc}"
            ) from exc
    if not text.strip():
        raise ValueError(f"Empty figure specification from {location}; use draw --spec")
    try:
        spec = json.loads(
            text, object_pairs_hook=_unique_pairs, parse_constant=_invalid_constant
        )
    except json.JSONDecodeError as exc:
        raise ValueError(
            f"Invalid figure JSON from {location} at line {exc.lineno}, "
            f"column {exc.colno}: {exc.msg}; generate input with draw --spec"
        ) from exc
    except ValueError as exc:
        raise ValueError(f"Invalid figure JSON from {location}: {exc}") from exc
    validate_spec(spec)
    return spec


def _embedded_tree_text(text):
    """Require exactly one inline Newick record, never an external resource."""
    from toytree.io.src.trees._text import tree_records

    if not text.strip().endswith(";") or text.lstrip().lower().startswith("#nexus"):
        raise ValueError(
            "spec.tree must contain one embedded Newick tree, not a path or URL"
        )
    try:
        records = tree_records(text)
    except Exception as exc:
        raise ValueError(f"Invalid embedded Newick tree: {exc}") from exc
    if len(records) != 1:
        raise ValueError("spec.tree must contain exactly one embedded Newick tree")
    return records[0]


def validate_spec(spec):
    """Check the specification and ordered layer references."""
    _json_text(spec)  # reject nonfinite values anywhere, including nested arrays
    check(spec, figure_schema())
    validate_draw_arguments(spec["draw"])
    _embedded_tree_text(spec["tree"])
    for key, kind in DRAW_FIELDS.items():
        if kind == "style":
            validate_style(spec["draw"].get(key), f"draw.{key}")
    seen = set()
    for layer in spec["layers"]:
        if layer["id"] in seen:
            raise ValueError(f"Duplicate layer ID: {layer['id']}")
        if "source" in layer and layer["source"] not in seen:
            raise ValueError(
                f"Layer {layer['id']}: source must identify an earlier layer"
            )
        validate_annotation_arguments(layer["method"], layer["arguments"])
        seen.add(layer["id"])


def draw_arguments(args):
    """Convert supplied drawing flags into serializable arguments."""
    result = {}
    for key, kind in DRAW_FIELDS.items():
        val = getattr(args, key, None)
        if val is None:
            continue
        if kind == "style":
            val = _style(val, "--" + key.replace("_", "-"))
        elif kind == "mask" and isinstance(val, tuple):
            val = {"groups": list(val)}
        elif isinstance(val, list):
            val = _scalar_or_list(val)
        result[key] = val
    for target in ("node", "edge", "tip"):
        fmt = getattr(args, target + "_labels_format", None)
        if fmt is not None:
            key = target + "_labels"
            feature = result.get(key)
            if not isinstance(feature, str):
                raise ValueError(f"--{target}-labels-format requires a label feature")
            result[key] = {"feature": feature, "format": fmt}
    for target in ("node", "edge", "tip_labels"):
        cmap = getattr(args, target + "_colormap", None)
        if cmap is not None:
            key = target + "_colors"
            feature = result.get(key)
            if not isinstance(feature, str):
                raise ValueError(
                    f'--{target.replace("_","-")}-colormap requires a colors feature'
                )
            result[key] = {"feature": feature, "cmap": cmap}
    validate_draw_arguments(result)
    return result


def make_spec(tree, arguments):
    """Snapshot tree data and resolve the chosen style defaults."""
    from dataclasses import asdict

    import toytree
    from toytree.drawing.src.draw.draw_toytree import get_tree_style_base

    style = get_tree_style_base(tree, tree_style=arguments.get("tree_style"))
    defaults = {key: val for key, val in asdict(style).items() if key in DRAW_FIELDS}
    # Pin the preset's values so replay does not resolve the preset again.
    defaults["tree_style"] = None
    if style.tree_style == "p" and "Ne" not in tree.features:
        defaults["edge_widths"] = None
    for key in ("node_sizes", "edge_widths"):
        if isinstance(defaults.get(key), tuple):
            defaults[key] = {
                "feature": defaults[key][0],
                "range": list(defaults[key][1:]),
            }
    if defaults.get("node_mask") is not None and isinstance(
        defaults["node_mask"], tuple
    ):
        defaults["node_mask"] = {"groups": list(defaults["node_mask"])}
    for key, val in arguments.items():
        if key == "tree_style":
            continue
        if key.endswith("style") and isinstance(val, dict):
            defaults[key].update({k.replace("-", "_"): v for k, v in val.items()})
        else:
            defaults[key] = val
    # JSON copies normalize style RGBA tuples; adapters restore them at execution.
    defaults = json.loads(json.dumps(defaults, allow_nan=False))
    features = sorted(set(tree.features) - {"idx", "dist", "height", "up", "children"})
    spec = dict(
        kind="toytree.figure",
        schema_version=1,
        creator=f"toytree {toytree.__version__}",
        tree=tree.write(features=features, include_metadata=True),
        draw=defaults,
        background="white",
        layers=[],
    )
    validate_spec(spec)
    from toytree.drawing.src.draw.draw_toytree import (
        get_tree_style_updated_by_draw_args,
    )

    # Validate feature values without a canvas, retaining declarative instructions.
    get_tree_style_updated_by_draw_args(
        tree,
        **{key: adapt(value, key) for key, value in deepcopy(spec["draw"]).items()},
    )
    return spec


def adapt(value, key=""):
    """Convert explicit JSON argument forms to Python drawing arguments."""
    if isinstance(value, dict):
        if "feature" in value:
            feature = value["feature"]
            if "range" in value:
                return (feature, *value["range"])
            if "format" in value:
                return (feature, value["format"])
            if "cmap" in value:
                return (feature, value["cmap"])
            return feature
        if "groups" in value:
            return tuple(value["groups"])
        return {
            k: (
                tuple(v)
                if k in {"fill", "stroke"} and isinstance(v, list) and len(v) == 4
                else v
            )
            for k, v in value.items()
        }
    if key == "bezier_fractions" and isinstance(value, list):
        return tuple(value)
    if key in {"node_mask", "edge_mask"} and isinstance(value, list):
        import numpy as np

        return np.array(value, dtype=bool)
    return value


def _selection(tree, selection, method=""):
    """Translate CLI selection without relying on differing API Boolean masks."""
    if "nodes" in selection:
        import numpy as np

        from toytree.data._src.interchange import selected_nodes

        nodes = selected_nodes(tree, [str(query) for query in selection["nodes"]])
        mask = np.zeros(tree.nnodes, dtype=bool)
        mask[[node.idx for node in nodes]] = True
        return mask[: tree.ntips] if method.startswith("tip-") else mask
    choice = selection["show"]
    if choice == "all":
        return (
            True,
            True,
            method not in {"edge-labels", "edge-markers", "edge-pies", "edges"},
        )
    if choice == "none":
        return (False, False, False)
    return tuple(choice == name for name in ("tips", "internal", "root"))


def execute_spec(spec):
    """Build one tree, one canvas, and all ordered annotation marks."""
    import toytree
    from toytree.drawing.src.axes.lifecycle import (
        invalidate_cartesian_fit_cache,
        stabilize_cartesian_fit,
    )

    validate_spec(spec)
    from toytree.io.src.trees.newick import parse_newick_string

    # Bypass generic file/URL loading: a figure is a self-contained snapshot.
    tree = parse_newick_string(_embedded_tree_text(spec["tree"]))
    canvas, axes, mark = tree.draw(**{k: adapt(v, k) for k, v in spec["draw"].items()})
    import toyplot.color

    if toyplot.color.css(spec["background"]) is None:
        raise ValueError("spec.background must be a valid CSS color")
    canvas.style["background-color"] = spec["background"]
    marks = {}
    for layer in spec["layers"]:
        entry = ANNOTATIONS[layer["method"]]
        kwargs = {
            k: adapt(v, k) for k, v in layer["arguments"].items() if k != "selection"
        }
        function = getattr(toytree.annotate, entry["function"])
        try:
            if "selection" in layer["arguments"]:
                kwargs["mask"] = _selection(
                    tree, layer["arguments"]["selection"], layer["method"]
                )
            if entry["source"]:
                source = marks[layer["source"]]
                if source is None:
                    raise ValueError("source layer produced no visible mark")
                result = function(tree, axes, source, **kwargs)
            else:
                result = function(tree, axes, **kwargs)
        except Exception as exc:
            raise ValueError(f"Layer {layer['id']} ({layer['method']}): {exc}") from exc
        marks[layer["id"]] = result
    invalidate_cartesian_fit_cache(axes)
    stabilize_cartesian_fit(axes)
    return canvas, axes, mark, marks


def _graphic_destination(args):
    """Resolve the final graphic filename and reject invalid output intent early."""
    output = str(args.output) if args.output is not None else None
    if output == "":
        raise ValueError("-o/--output requires a nonempty file path")
    if args.open and output == "-":
        raise ValueError("--open requires a saved file, not -o -")
    formats = {"svg", "pdf", "png", "html"}
    fmt = args.format
    if fmt is not None:
        fmt = fmt.lower()
        if fmt not in formats:
            raise ValueError("graphic format must be svg, pdf, png, or html")
    destination = Path(output) if output and output != "-" else None
    if destination is not None:
        if destination.is_dir():
            raise ValueError(f"Output must be a file, not a directory: {destination}")
        suffix = destination.suffix.lower().lstrip(".")
        fmt = fmt or (suffix if suffix in formats else "pdf")
        destination = destination.with_suffix("." + fmt)
        if not destination.parent.is_dir():
            raise ValueError(f"Output directory does not exist: {destination.parent}")
        if destination.is_dir():
            raise ValueError(f"Output must be a file, not a directory: {destination}")
    return fmt or "pdf", destination


def _protect_specification(source, destination):
    """Do not overwrite the input specification after suffix resolution."""
    if source is None or str(source) == "-" or destination is None:
        return
    source = Path(source)
    same = source.resolve() == destination.resolve()
    if not same and source.exists() and destination.exists():
        same = source.samefile(destination)
    if same:
        raise ValueError(
            "graphic output would overwrite the input specification; "
            "choose another -o path"
        )


def export_figure(spec, args):
    """Render completely before publishing a graphic or opening it."""
    import toytree

    fmt, destination = _graphic_destination(args)
    canvas, _, _, _ = execute_spec(spec)
    # Export completely before publishing bytes or replacing the destination.
    with tempfile.TemporaryDirectory(prefix="toytree-render-") as directory:
        path = Path(directory) / ("figure." + fmt)
        toytree.save(canvas, path)
        payload = path.read_bytes()
    if destination is not None:
        publish(payload, destination)
    elif args.open:
        # Reserve a retained filename, but remove it if publication fails.
        with tempfile.NamedTemporaryFile(
            prefix="toytree-", suffix="." + fmt, delete=False
        ) as out:
            destination = Path(out.name)
        try:
            publish(payload, destination)
        except BaseException:
            destination.unlink(missing_ok=True)
            raise
    else:
        publish(payload, None)
        return
    if args.open:
        from .cli_draw import open_with_default_viewer

        try:
            if not open_with_default_viewer(str(destination)):
                raise OSError("no default application accepted the file")
        except Exception as exc:
            raise OSError(f"Saved {destination}, but could not open it: {exc}") from exc


def run_render(args):
    """Render one self-contained figure after validating its inputs and output."""
    if args.schema:
        print(_json_text(figure_schema()), end="")
        return 0
    _, destination = _graphic_destination(args)
    _protect_specification(args.input, destination)
    spec = read_spec(args.input)
    export_figure(spec, args)
    return 0


def run_annotate(args):
    """Append one validated annotation without parsing the stored tree."""
    method = getattr(args, "method", None)
    if method is None:
        if not args.list:
            raise ValueError("choose an annotation method or use --list")
        if args.json:
            print(_json_text(annotation_discovery()), end="")
        else:
            print("\n".join(ANNOTATIONS))
        return
    if args.schema:
        print(_json_text(annotation_schema(method)), end="")
        return
    if args.list or args.json:
        raise ValueError("--list and --json describe methods; omit the method name")
    entry = ANNOTATIONS[method]
    arguments = {
        key: deepcopy(field["default"])
        for key, field in entry["parameters"].items()
        if not field.get("inherited") and not field.get("required")
    }
    if "selection_default" in entry:
        arguments["selection"] = {"show": entry["selection_default"]}
    for key, field in entry["parameters"].items():
        if hasattr(args, key):
            val = getattr(args, key)
            explicit_array = (
                isinstance(val, list) and len(val) == 1 and isinstance(val[0], list)
            )
            if explicit_array:
                val = val[0]
            if field["kind"] == "style":
                parsed = _style(val, "--" + key.replace("_", "-"))
                val = parsed
            elif key == "hover" and not explicit_array and val == []:
                val = True
            elif key in {"data", "spans", "ends"} and isinstance(val, list):
                if (
                    not explicit_array
                    and len(val) == 1
                    and isinstance(val[0], (str, dict))
                ):
                    val = val[0]
            elif (
                not explicit_array
                and isinstance(val, list)
                and key
                not in {
                    "colors",
                    "bezier_fractions",
                    "position",
                    "offset",
                    "limits",
                    "ticks",
                    "tick_labels",
                    "tick_locations",
                    "labels",
                }
            ):
                val = _scalar_or_list(val)
            elif not explicit_array and key == "labels" and method != "legend":
                val = _scalar_or_list(val)
            arguments[key] = val
    feature = getattr(args, "color_feature", None)
    cmap = getattr(args, "cmap", None)
    if "colors" in entry["parameters"]:
        if cmap is not None:
            if hasattr(args, "colors"):
                raise ValueError("use either --colors or --cmap")
            arguments["colors"] = cmap
    elif cmap and not feature:
        raise ValueError("--cmap requires --color-feature")
    if feature:
        if hasattr(args, "color"):
            raise ValueError("use either --color or --color-feature")
        arguments["color"] = {"feature": feature, **({"cmap": cmap} if cmap else {})}
    fmt = getattr(args, "labels_format", None)
    if fmt is not None:
        if not isinstance(arguments.get("labels"), str):
            raise ValueError("--labels-format requires a label feature")
        arguments["labels"] = {"feature": arguments["labels"], "format": fmt}
    if getattr(args, "show", None):
        arguments["selection"] = {"show": args.show}
    if getattr(args, "nodes", None):
        arguments["selection"] = {"nodes": args.nodes}
    # Validate options before reading a pipe or touching a destination.
    for flag in ("id", "source", "color_feature", "cmap"):
        text = getattr(args, flag, None)
        if text is not None and not text.strip():
            raise ValueError(f"--{flag.replace('_', '-')} cannot be empty")
    if entry["source"] and not args.source:
        raise ValueError(f"{method} requires --source ID")
    arguments = json.loads(_json_text(arguments))
    validate_annotation_arguments(method, arguments)
    _spec_destination(args.output)
    spec = read_spec(args.input)
    ids = {layer["id"] for layer in spec["layers"]}
    number = len(ids) + 1
    while f"layer-{number}" in ids:
        number += 1
    layer = {
        "id": args.id or f"layer-{number}",
        "method": method,
        "arguments": arguments,
    }
    if entry["source"]:
        layer["source"] = args.source
    spec["layers"].append(layer)
    write_spec(spec, args.output)
