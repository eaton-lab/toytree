#!/usr/bin/env python


def open_with_default_viewer(path: str) -> bool:
    """Try to open a file with the system's default app."""
    import os
    import platform
    import shutil
    import subprocess
    import webbrowser
    from pathlib import Path

    path = os.path.abspath(path)
    system = platform.system()

    try:
        if system == "Windows":
            os.startfile(path)  # type: ignore[attr-defined]
            return True

        if system == "Darwin":
            subprocess.Popen(["open", path])
            return True

        opener = (
            shutil.which("xdg-open")
            or shutil.which("gio")
            or shutil.which("gnome-open")
            or shutil.which("kde-open")
        )
        if opener:
            command = (
                [opener, "open", path] if Path(opener).name == "gio" else [opener, path]
            )
            subprocess.Popen(command)
            return True

        file_url = Path(path).as_uri()
        if webbrowser.open(file_url):
            return True

    except Exception as exc:
        raise OSError("could not find a default viewer to open drawing file") from exc
    return False


def run_draw(args):
    """Create a figure specification and optionally render it immediately."""
    import json

    from ._figure_registry import draw_schema

    if args.schema:
        print(json.dumps(draw_schema(), indent=2))
        return 0
    if args.spec and (args.format or args.open):
        raise ValueError("--spec cannot be combined with --format or --open")
    if not (args.spec or args.output or args.format or args.open):
        raise ValueError(
            "draw requires -o FILE, -f FORMAT, --open, or --spec; "
            "use toytree view for terminal display"
        )
    if args.open and str(args.output) == "-":
        raise ValueError("--open requires a saved file, not -o -")
    from ._publication import protect_input_file
    from ._tree_transport import read_tree_auto, resolve_input_arg
    from .cli_figure import (
        _graphic_destination,
        _spec_destination,
        draw_arguments,
        export_figure,
        make_spec,
        write_spec,
    )

    if args.spec:
        _spec_destination(args.output)
        destination = args.output
    else:
        _, destination = _graphic_destination(args)
    protect_input_file(
        args.input,
        destination,
        tree_input=True,
        message=(
            "Drawing output cannot overwrite the input tree; choose another -o path."
        ),
    )
    arguments = draw_arguments(args)
    tree = read_tree_auto(
        resolve_input_arg(args.input), internal_labels=args.internal_labels
    )
    if args.ladderize:
        tree = tree.mod.ladderize(inplace=False)
    spec = make_spec(tree, arguments)
    if args.spec:
        write_spec(spec, args.output)
    else:
        export_figure(spec, args)
    return 0
