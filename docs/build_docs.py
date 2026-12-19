#!/usr/bin/env python
"""Build tutorials and generated API references without editing published sources.

Run ``python docs/build_docs.py`` from a checkout with the docs extra installed.
The intermediate tree lives in ignored ``build/api-reference``; final files go
to ignored ``site`` unless ``--site-dir`` selects another output directory.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import yaml
from api_reference import collect_api, finish_reference, write_reference

ROOT = Path(__file__).resolve().parents[1]


def prepare(root: Path, site_url: str | None = None) -> tuple[Path, dict]:
    """Stage the manual pages and generate references in a managed build directory."""
    stage = root / "build/api-reference"
    marker = stage / ".generated-by-toytree-docs"
    if stage.exists():
        if not marker.is_file():
            raise ValueError(
                f"Refusing to replace an unmanaged build directory: {stage}"
            )
        shutil.rmtree(stage)
    stage.mkdir(parents=True)
    marker.write_text("Generated documentation; safe to regenerate.\n")
    pages = stage / "pages"
    shutil.copytree(root / "docs/pages", pages)
    config = yaml.safe_load((root / "mkdocs.yml").read_text())
    if site_url is not None:
        config["site_url"] = site_url.rstrip("/") + "/"
    sections = json.loads((root / "docs/api_sections.json").read_text())["sections"]
    inventory = collect_api(root, sections)
    write_reference(inventory, pages, config["site_url"])
    config["docs_dir"] = "pages"
    # Zensical requires its output beneath the configuration's project root.
    # Build here first, then publish the completed tree to the requested path.
    config["site_dir"] = "site"
    config["plugins"].append(
        {
            "mkdocstrings": {
                "enable_inventory": True,
                "handlers": {
                    "python": {
                        "paths": ["../.."],
                        "options": {
                            "allow_inspection": False,
                            "docstring_style": "numpy",
                            "docstring_section_style": "list",
                            "show_source": False,
                            "show_signature": False,
                            "show_root_heading": False,
                            "members": False,
                            "show_bases": False,
                        },
                    }
                },
            },
        }
    )
    if "attr_list" not in config["markdown_extensions"]:
        config["markdown_extensions"].append("attr_list")
    config["nav"].append(
        {
            "API Reference": [
                {"Overview": "reference/index.md"},
                {
                    "Drawing": [
                        {"Draw methods": "reference/drawing.md"},
                        *[
                            {
                                s[
                                    "title"
                                ]: f"reference/{s['module'].replace('.', '-')}.md"
                            }
                            for s in sections
                            if s.get("group") == "Drawing"
                        ],
                    ],
                },
                *[
                    {s["title"]: f"reference/{s['module'].replace('.', '-')}.md"}
                    for s in sections
                    if s.get("group") != "Drawing"
                    if any(o["section"] == s["module"] for o in inventory["objects"])
                ],
            ]
        }
    )
    output = stage / "mkdocs.yml"
    output.write_text(yaml.safe_dump(config, sort_keys=False))
    return output, inventory


def main() -> int:
    """Generate references and build one documentation site serially."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-dir", type=Path, default=ROOT / "site")
    parser.add_argument("--generate-only", action="store_true")
    parser.add_argument(
        "--site-url", help="Canonical URL, including the version prefix"
    )
    args = parser.parse_args()
    output = args.site_dir.resolve()
    # Zensical clears the selected output. Never point it at project sources.
    if (output != ROOT / "site" and output.is_relative_to(ROOT)) or ROOT.is_relative_to(
        output
    ):
        parser.error("Choose site/ or a separate directory outside the checkout")
    if output.exists() and output != ROOT / "site":
        if (
            any(output.iterdir())
            and not (output / ".generated-by-toytree-docs").is_file()
        ):
            parser.error(
                "The output directory is nonempty and was not created by this builder"
            )
    config, inventory = prepare(ROOT, args.site_url)
    print(
        f"Generated {len(inventory['exports'])} exports and "
        f"{len(inventory['objects'])} API entries in {config.parent}",
        flush=True,
    )
    if not args.generate_only:
        env = os.environ.copy()
        env.setdefault("RAYON_NUM_THREADS", "1")
        subprocess.run(
            [sys.executable, "-m", "zensical", "build", "-f", str(config)],
            cwd=ROOT,
            env=env,
            check=True,
        )
        finish_reference(inventory, config.parent / "site")
        if output.exists():
            shutil.rmtree(output)
        shutil.copytree(config.parent / "site", output)
        (output / ".generated-by-toytree-docs").write_text("Generated documentation.\n")
        print(f"Built documentation in {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
