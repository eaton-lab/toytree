"""Extract the public API without importing ToyTree or optional dependencies.

Both documentation renderings and the JSON inventory use these records.
Lazy exports come from the implementation registries. Decorators supply bound
calling forms; source-only modules are never independently advertised as APIs.
"""

from __future__ import annotations

import ast
import json
import re
import subprocess
from functools import lru_cache
from html.parser import HTMLParser
from pathlib import Path

import griffe

BOUND_APIS = {
    "TreeModAPI": "tree.mod",
    "TreeDistanceAPI": "tree.distance",
    "TreeEnumAPI": "tree.enum",
    "PhyloCompAPI": "tree.pcm",
    "AnnotationAPI": "tree.annotate",
    "ToyTree": "tree",
}

INSTANCE_NAMES = {
    "toytree.ToyTree": "tree",
    "toytree.MultiTree": "trees",
    "toytree.Node": "node",
    "toytree.Alignment": "alignment",
}


def module_file(root: Path, module: str) -> Path:
    """Locate a source module without executing its package initializer."""
    path = root.joinpath(*module.split("."))
    return path / "__init__.py" if path.is_dir() else path.with_suffix(".py")


@lru_cache(maxsize=None)
def literal_assignments(path: Path) -> dict:
    """Read literal registry declarations; never evaluate Python expressions."""
    values = {}
    for node in ast.parse(path.read_text()).body:
        if isinstance(node, ast.Assign):
            try:
                value = ast.literal_eval(node.value)
            except (ValueError, TypeError):
                continue
            for target in node.targets:
                if isinstance(target, ast.Name):
                    values[target.id] = value
    return values


def lazy_exports(root: Path, module: str) -> tuple[dict, dict]:
    """Resolve literal lazy registries, including the separate PCM registry."""
    path = module_file(root, module)
    values = literal_assignments(path)
    groups = values.get("_MODULE_EXPORTS", {})
    # PCM owns its export table separately. Follow this declaration rather
    # than maintaining a second list of function names in the documentation.
    for node in ast.parse(path.read_text()).body:
        if isinstance(node, ast.ImportFrom) and node.module:
            for alias in node.names:
                if alias.asname == "_MODULE_EXPORTS":
                    groups = literal_assignments(module_file(root, node.module))[
                        alias.name
                    ]
    exports = {
        name: f"{owner}.{name}" for owner, names in groups.items() for name in names
    }
    exports.update(
        {
            name: ".".join(target)
            for name, target in values.get("_LAZY_ATTRS", {}).items()
        }
    )
    tree_only = {
        name: ".".join(target)
        for name, target in values.get("_TREE_API_ONLY_ATTRS", {}).items()
    }
    for name in tree_only:
        exports.pop(name, None)
    return exports, tree_only


def public_exports(root: Path, loader, module: str) -> tuple[dict, dict]:
    """Return the actual package export surface, excluding implementation modules."""
    exports, tree_only = lazy_exports(root, module)
    if exports:
        return exports, tree_only
    obj = loader.modules_collection[module]
    names = obj.exports if obj.exports is not None else obj.members
    for name in sorted(names):
        if name.startswith("_"):
            continue
        member = obj.members[name]
        # Imported Toyplot types belong to Toyplot's reference. Skip external
        # aliases before resolving them, keeping extraction source-only.
        if member.is_alias and not member.target_path.startswith("toytree."):
            continue
        target = member.final_target if member.is_alias else member
        if target.is_module or not target.path.startswith("toytree."):
            continue
        exports[name] = target.path
    return exports, tree_only


def signature(obj, name: str, *, bound: bool = False) -> str:
    """Render a callable signature, removing only the bound first argument."""
    if obj.is_function:
        params = list(obj.parameters)
        if bound and params:
            params = params[1:]
        function = griffe.Function(
            name, parameters=griffe.Parameters(*params), returns=obj.returns
        )
        return function.signature()
    if obj.is_class:
        return obj.signature(name=name)
    annotation = str(obj.annotation) if obj.annotation else None
    return f"{name}: {annotation}" if annotation else name


def bound_names(obj) -> list[str]:
    """Find tree-bound spellings from the decorators that register them."""
    names = []
    for decorator in getattr(obj, "decorators", []):
        match = re.fullmatch(
            r"add_(?:subpackage|toytree)_method\((\w+)\)", str(decorator.value)
        )
        if match:
            owner = match[1]
            if owner not in BOUND_APIS:
                raise ValueError(f"Undocumented tree API decorator: {owner}")
            names.append(f"{BOUND_APIS[owner]}.{obj.name}")
    return sorted(names)


def provenance(root: Path) -> dict:
    """Identify the source revision without changing Git or importing ToyTree."""
    git = [
        "git",
        "-c",
        "core.preloadIndex=false",
        "-c",
        "index.threads=1",
        "-c",
        "core.fsmonitor=false",
    ]
    result = subprocess.run(
        [*git, "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True
    )
    commit = result.stdout.strip() if result.returncode == 0 else None
    dirty = None
    if commit:
        result = subprocess.run(
            [*git, "diff", "--quiet", "HEAD", "--", "toytree"], cwd=root
        )
        if result.returncode not in (0, 1):
            raise RuntimeError("Cannot determine source modification status")
        dirty = result.returncode == 1
        untracked = subprocess.run(
            [*git, "ls-files", "--others", "--exclude-standard", "--", "toytree"],
            cwd=root,
            capture_output=True,
            text=True,
            check=True,
        )
        dirty = dirty or bool(untracked.stdout)
    return {
        "package": "toytree",
        "version": literal_assignments(root / "toytree/__init__.py")["__version__"],
        "source_commit": commit,
        "source_dirty": dirty,
    }


def collect_api(root: Path, sections: list[dict]) -> dict:
    """Collect exported objects, public class members, and equivalent call forms."""
    literal_assignments.cache_clear()
    loader = griffe.GriffeLoader(
        search_paths=[root], allow_inspection=False, docstring_parser="numpy"
    )
    loader.load("toytree")
    meta = provenance(root)
    records = {}
    source_to_record = {}
    export_names = []

    def add(name, target, section, *, bound=False):
        obj = loader.modules_collection[target]
        obj = obj.final_target if obj.is_alias else obj
        if ".experimental." in obj.path:
            raise ValueError(f"Experimental object exported publicly: {name}")
        if obj.path in source_to_record:
            record = source_to_record[obj.path]
            if name != record["name"]:
                record["aliases"].append(
                    {"name": name, "signature": signature(obj, name, bound=bound)}
                )
            return record
        source = obj.filepath.relative_to(root).as_posix()
        params = getattr(obj, "parameters", [])
        if obj.is_class and "__init__" in obj.members:
            params = obj.members["__init__"].parameters
        params = list(params)
        if params and (bound or obj.is_class):
            params = params[1:]
        record = {
            "name": name,
            "kind": obj.kind.value,
            "section": section,
            "target": obj.path,
            "signature": signature(obj, name, bound=bound),
            "parameters": [
                {
                    "name": p.name,
                    "kind": p.kind.value,
                    "annotation": str(p.annotation) if p.annotation else None,
                    "default": str(p.default) if p.default is not None else None,
                }
                for p in params
            ],
            "returns": str(obj.returns) if obj.is_function and obj.returns else None,
            "docstring": obj.docstring.value if obj.docstring else "",
            "source": {"path": source, "line": obj.lineno},
            "aliases": [],
        }
        record["source"]["url"] = (
            f"https://github.com/eaton-lab/toytree/blob/{meta['source_commit']}/"
            f"{source}#L{obj.lineno or 1}"
            if meta["source_commit"] and not meta["source_dirty"]
            else None
        )
        records[name] = record
        source_to_record[obj.path] = record
        for alias in bound_names(obj):
            record["aliases"].append(
                {"name": alias, "signature": signature(obj, alias, bound=True)}
            )
        if obj.is_class:
            for member_name, member in sorted(obj.members.items()):
                if member_name.startswith("_"):
                    continue
                if member.is_alias:
                    member = member.final_target
                if member.is_function or member.is_attribute:
                    is_bound = (
                        member.is_function and "staticmethod" not in member.labels
                    )
                    child = add(
                        f"{name}.{member_name}", member.path, section, bound=is_bound
                    )
                    if name in INSTANCE_NAMES:
                        alias = f"{INSTANCE_NAMES[name]}.{member_name}"
                        child["aliases"].append(
                            {
                                "name": alias,
                                "signature": signature(member, alias, bound=is_bound),
                            }
                        )
        return record

    for section in sections:
        module = section["module"]
        exports, tree_only = public_exports(root, loader, module)
        for name, target in sorted(exports.items()):
            public_name = f"{module}.{name}"
            export_names.append(public_name)
            add(public_name, target, module)
        for name, target in sorted(tree_only.items()):
            obj = loader.modules_collection[target]
            names = bound_names(obj)
            if not names:
                raise ValueError(f"Tree-only export has no binding: {target}")
            add(names[0], target, module, bound=True)
    aliases = {}
    for record in records.values():
        unique = {
            a["name"]: a for a in record["aliases"] if a["name"] != record["name"]
        }
        record["aliases"] = [unique[k] for k in sorted(unique)]
        for alias in record["aliases"]:
            previous = aliases.setdefault(alias["name"], record["name"])
            if previous != record["name"]:
                raise ValueError(f"Conflicting public alias: {alias['name']}")
    return {
        "schema_version": 1,
        **meta,
        "sections": sections,
        "exports": sorted(export_names),
        "aliases": dict(sorted(aliases.items())),
        "objects": [records[k] for k in sorted(records)],
    }


def markdown_docstring(text: str) -> str:
    """Make NumPy section headings and doctest examples readable as Markdown."""
    lines = text.splitlines()
    result = []
    i = 0
    while i < len(lines):
        if i + 1 < len(lines) and re.fullmatch(r"-{3,}", lines[i + 1]):
            result.extend(["#### " + lines[i], ""])
            i += 2
        elif lines[i].startswith(">>>"):
            result.append("```pycon")
            while i < len(lines) and lines[i].strip():
                result.append(lines[i])
                i += 1
            result.append("```")
        else:
            result.append(lines[i])
            i += 1
    return "\n".join(result)


def finish_reference(inventory: dict, site: Path) -> None:
    """Check public anchors and export a public-name Sphinx inventory.

    The HTML renderer uses implementation targets to resolve docstrings. Its native
    inventory therefore contains implementation names. Export the public names and
    aliases instead, pointing at the explicit public anchors in the rendered pages.
    """
    from mkdocstrings import Inventory

    class Anchors(HTMLParser):
        def __init__(self):
            super().__init__()
            self.ids = set()

        def handle_starttag(self, tag, attrs):
            for key, value in attrs:
                if key == "id":
                    self.ids.add(value)

    anchors = {}
    result = Inventory(project="toytree", version=inventory["version"])
    for record in inventory["objects"]:
        slug = record["section"].replace(".", "-")
        if slug not in anchors:
            parser = Anchors()
            parser.feed((site / "reference" / slug / "index.html").read_text())
            anchors[slug] = parser.ids
            text = (site / "reference" / f"{slug}.txt").read_text()
            if "::: " in text:
                raise ValueError(f"Unresolved agent documentation: {slug}")
        if record["name"] not in anchors[slug]:
            raise ValueError(f"Missing public HTML anchor: {record['name']}")
        uri = f"reference/{slug}/#{record['name']}"
        role = {"function": "function", "class": "class", "attribute": "attribute"}[
            record["kind"]
        ]
        result.register(record["name"], "py", role, uri)
        for alias in record["aliases"]:
            result.register(alias["name"], "py", role, uri)
    (site / "objects.inv").write_bytes(result.format_sphinx())


def write_drawing_reference(inventory: dict, reference: Path, stamp: str, base: str):
    """Link drawing workflows to the canonical API entries."""
    records = {obj["name"]: obj for obj in inventory["objects"]}
    for plain in (False, True):

        def symbol(name):
            canonical = inventory["aliases"].get(name, name)
            obj = records[canonical]
            slug = obj["section"].replace(".", "-")
            url = obj["url"] if plain else f"{slug}.md#{canonical}"
            return f"[`{name}`]({url})"

        def section(module, label):
            slug = module.replace(".", "-")
            url = f"{base}/reference/{slug}.txt" if plain else f"{slug}.md"
            return f"[{label}]({url})"

        tutorial = f"{base}/drawing-basics/" if plain else "../drawing-basics.md"
        content = (
            f"# Drawing\n\n{stamp}\n"
            "Start with a draw method, choose the appearance and layout, then add "
            "annotations to the returned axes. The links below lead to complete "
            "signatures, parameter descriptions, and return values. "
            f"See [drawing basics]({tutorial}) for a worked example.\n\n"
            "## Draw methods\n\n"
            f"- {symbol('tree.draw')} — draw one tree. See "
            "the `tree_style`, `layout`, label, edge, and node options here.\n"
            f"- {symbol('trees.draw')} — draw a collection of trees with "
            "`MultiTree.draw`.\n\n"
            "## Styles\n\n"
            "Use `tree_style` to select a built-in appearance, and individual "
            "draw arguments to customize it. "
            f"{symbol('toytree.core.TreeStyle')} and "
            f"{symbol('toytree.core.SubStyle')} describe the style fields; "
            f"{symbol('toytree.core.get_base_tree_style_by_name')} retrieves "
            "a built-in style.\n\n"
            f"{section('toytree.core', 'Full style reference')}\n\n"
            "## Layouts\n\n"
            "Choose a projection with the `layout` argument to `draw`. "
            "The layout classes describe how node positions are calculated: "
            f"{symbol('toytree.layout.LinearLayout')}, "
            f"{symbol('toytree.layout.CircularLayout')}, and "
            f"{symbol('toytree.layout.UnrootedLayout')}.\n\n"
            f"{section('toytree.layout', 'Full layout reference')}\n\n"
            "## Annotations\n\n"
            "After drawing, pass the returned axes to `tree.annotate` methods. "
            "For example, add tip text with "
            f"{symbol('tree.annotate.add_tip_text')}, trait tiles with "
            f"{symbol('tree.annotate.add_tip_tiles')}, or branch labels with "
            f"{symbol('tree.annotate.add_edge_labels')}. "
            "The annotation reference also covers markers, bars, paths, legends, "
            "and scale bars.\n\n"
            f"{section('toytree.annotate', 'Full annotation reference')}\n\n"
            "## Colors\n\n"
            f"{symbol('toytree.color.ToyColor')} represents colors; "
            f"{symbol('toytree.color.color_cycler')} cycles through a palette.\n\n"
            f"{section('toytree.color', 'Full color reference')}\n\n"
            "## Drawing objects\n\n"
            "`tree.draw()` returns a canvas, axes, and a "
            f"{symbol('toytree.drawing.ToyTreeMark')}. "
            "The drawing-object reference describes the mark's coordinates, "
            "extents, and scale information, along with the lower-level drawing "
            "function.\n\n"
            f"{section('toytree.drawing', 'Full drawing-object reference')}\n"
        )
        if not plain:
            content = content.replace(
                "## Draw methods", "[Plain Markdown](drawing.txt)\n\n## Draw methods", 1
            )
        suffix = "txt" if plain else "md"
        (reference / f"drawing.{suffix}").write_text(content)


def write_reference(inventory: dict, pages: Path, site_url: str) -> None:
    """Write HTML build inputs and expanded agent documents from the same records."""
    reference = pages / "reference"
    reference.mkdir(parents=True, exist_ok=True)
    base = site_url.rstrip("/")
    revision = inventory["source_commit"] or "unavailable"
    stamp = (
        f"ToyTree {inventory['version']} · source commit `{revision}`. "
        f"Source modified: {inventory['source_dirty']}.\n"
    )
    intro = (
        "# API reference\n\n" + stamp + "\n"
        "This reference describes public objects exported by ToyTree and their "
        "public methods and attributes. Tutorials explain how to choose and use "
        "these methods. Match this reference to your installed package version; "
        "a development version may include APIs absent from a released package.\n\n"
        "Functions attached to tree objects list both calling forms. For example, "
        "`toytree.mod.root(tree, ...)` and `tree.mod.root(...)` use the same "
        "implementation. Private and experimental modules are outside this "
        "reference.\n\n"
        "[Machine-readable inventory](api.json) · "
        "[Markdown index](index.txt) · [Agent guide](../llms.txt)\n\n"
    )
    drawing_description = "Draw methods, styles, layouts, annotations, and colors"
    human_index = [intro, f"- [Drawing](drawing.md) — {drawing_description}\n"]
    text_index = [
        intro,
        f"- [Drawing]({base}/reference/drawing.txt) — {drawing_description}\n",
    ]
    llms = [
        "# ToyTree\n\n> Python tools for phylogenetic trees, visualization, "
        "and comparative analyses.\n\n" + stamp + "\n"
        "Use public import paths and the calling forms below. Check assumptions, "
        "units, mutation behavior, returned results, and optional dependencies "
        "in each entry and its tutorial. An API listing is not a claim of "
        "scientific validation. Source links provide implementation details.\n\n"
        "## API reference\n"
        f"- [Drawing]({base}/reference/drawing.txt): {drawing_description}.\n"
    ]
    for section in inventory["sections"]:
        module = section["module"]
        slug = module.replace(".", "-")
        title = section["title"]
        tutorial = section["tutorial"]
        if tutorial and not (pages / tutorial).is_file():
            raise ValueError(f"Missing tutorial for {module}: {tutorial}")
        records = [o for o in inventory["objects"] if o["section"] == module]
        classes = {o["name"] for o in records if o["kind"] == "class"}
        if not records:
            continue
        header = f"# {title}\n\n{stamp}\n"
        human = [header, f"[Plain Markdown]({slug}.txt)\n\n"]
        plain = [header]
        if tutorial:
            human.append(f"[Tutorial](../{tutorial})\n\n")
            plain.append(f"[Tutorial]({base}/{Path(tutorial).stem}/)\n\n")
        for record in records:
            record["url"] = f"{base}/reference/{slug}/#{record['name']}"
            record["markdown_url"] = f"{base}/reference/{slug}.txt"
            level = "###" if record["name"].rsplit(".", 1)[0] in classes else "##"
            heading = f"{level} `{record['name']}`"
            common = f"\n\n```python\n{record['signature']}\n```\n\n"
            if record["aliases"]:
                common += (
                    "Equivalent calling forms:\n\n"
                    + "\n".join(
                        f"- `{alias['signature']}`" for alias in record["aliases"]
                    )
                    + "\n\n"
                )
            if record["source"]["url"]:
                common += f"[Source]({record['source']['url']})\n\n"
            human.append(heading + f" {{#{record['name']}}}" + common)
            human.append(
                f"::: {record['target']}\n    options:\n"
                "      members: false\n      show_root_heading: false\n"
                "      show_root_toc_entry: false\n      show_signature: false\n\n"
            )
            plain.append(
                heading + common + markdown_docstring(record["docstring"]) + "\n\n"
            )
        (reference / f"{slug}.md").write_text("".join(human))
        # .txt is served verbatim by both builders; its content is Markdown.
        (reference / f"{slug}.txt").write_text("".join(plain))
        human_index.append(f"- [{title}]({slug}.md) — `{module}`\n")
        text_index.append(f"- [{title}]({base}/reference/{slug}.txt) — `{module}`\n")
        llms.append(f"- [{title}]({base}/reference/{slug}.txt): `{module}`\n")
    write_drawing_reference(inventory, reference, stamp, base)
    llms.extend(
        [
            "\n## Structured lookup\n\n",
            f"- [API inventory]({base}/reference/api.json): "
            "version, signatures, aliases, docstrings, and source links.\n",
            "\n## Tutorials\n\n",
            f"- [Quick guide]({base}/quick_guide/): common workflows and examples.\n",
            f"- [Pandas and features]({base}/data-pandas/): "
            "tabular inputs and feature metadata.\n",
            f"- [Inference]({base}/infer/): choosing inference workflows.\n",
        ]
    )
    (reference / "index.md").write_text("".join(human_index))
    (reference / "index.txt").write_text("".join(text_index))
    (reference / "api.json").write_text(
        json.dumps(inventory, indent=2, ensure_ascii=False) + "\n"
    )
    (pages / "llms.txt").write_text("".join(llms))
