#!/usr/bin/env python
"""Publish canonical CLI Markdown and run the actual guide examples.

Usage (from the repository root, in the development environment)::

    python docs/cli_docs.py --examples --refresh-assets
    python docs/cli_docs.py
    python docs/cli_docs.py --check

Examples execute in fresh directories. Refreshing assets uses their outputs,
including the annotated input tree, reconstruction, table excerpt, and SVGs.
No notebook or scientific implementation is changed by this helper.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if __package__:
    from .nb_to_md import _insert_page_hook
else:
    from nb_to_md import _insert_page_hook

DOCS = Path(__file__).resolve().parent
ROOT = DOCS.parent
PAGES = (
    "command-line",
    "cli-trees",
    "cli-data",
    "cli-figures",
    "cli-analysis",
    "cli-for-agents",
    "cli-pipelines",
)
INPUTS = ("tree.nwk", "traits.tsv", "intervals.tsv")
GENERATED = {
    "annotated.nwk": ("cli-data", "annotated.nwk"),
    "ancestral.nwk": ("cli-analysis", "ancestral.nwk"),
    "habitats.svg": ("cli-figures", "habitats.svg"),
    "ancestral.svg": ("cli-figures", "ancestral.svg"),
}


def blocks(page):
    """Read runnable examples from canonical source, not a copied test script."""
    return re.findall(
        r"^```bash\n(.*?)^```", (DOCS / f"{page}.md").read_text(), re.M | re.S
    )


def normalize_svg(text):
    """Make Toyplot's random IDs stable while retaining distinct references."""
    ids = {}

    def replace(match):
        return ids.setdefault(match[0], f"cli-figure-{len(ids)}")

    return re.sub(r"t[0-9a-f]{32}", replace, text)


def run_examples(workdir):
    """Run all guide blocks from clean page directories, returning their outputs."""
    env = dict(os.environ)
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", "")
    env["PYTHONPATH"] = str(ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["PYTHONHASHSEED"] = "0"
    outputs = {}
    # Build downloadable intermediates from their documented workflows first.
    order = (
        "cli-data",
        "cli-analysis",
        "command-line",
        "cli-trees",
        "cli-figures",
        "cli-for-agents",
        "cli-pipelines",
    )
    for page in order:
        directory = workdir / page
        directory.mkdir()
        for filename in INPUTS:
            shutil.copyfile(DOCS / "cli-assets" / filename, directory / filename)
        if page != "cli-data":
            shutil.copyfile(
                workdir / "cli-data" / "annotated.nwk", directory / "annotated.nwk"
            )
        if page == "cli-figures":
            shutil.copyfile(
                workdir / "cli-analysis" / "ancestral.nwk", directory / "ancestral.nwk"
            )
        outputs[page] = []
        for index, script in enumerate(blocks(page), 1):
            print(f"{page}: example {index}", flush=True)
            result = subprocess.run(
                ["bash", "-euo", "pipefail", "-c", script],
                cwd=directory,
                env=env,
                stdin=subprocess.DEVNULL,
                capture_output=True,
                text=True,
                timeout=120,
            )
            if result.returncode:
                raise RuntimeError(
                    f"{page} example {index} exited {result.returncode}:\n"
                    f"{script}\n{result.stdout}\n{result.stderr}"
                )
            outputs[page].append(result)
    return outputs


def refresh_assets(workdir, outputs):
    """Copy only the documented downloadable outputs and figure previews."""
    for name, (page, filename) in GENERATED.items():
        text = (workdir / page / filename).read_text()
        if name.endswith(".svg"):
            text = normalize_svg(text)
        (DOCS / "cli-assets" / name).write_text(text)
    excerpt = next(
        result.stdout
        for script, result in zip(blocks("cli-data"), outputs["cli-data"])
        if "--long" in script
    ).rstrip()
    page = DOCS / "cli-data.md"
    text, count = re.subn(
        r"(<!-- cli-output: probability-rows -->\n```output\n).*?(\n```)",
        lambda match: match[1] + excerpt + match[2],
        page.read_text(),
        flags=re.S,
    )
    if count != 1:
        raise ValueError("Expected one probability output excerpt")
    page.write_text(text)


def publish(*, check=False):
    """Synchronize CLI pages/assets deterministically; check mode never writes."""

    def page_text(page):
        text = _insert_page_hook((DOCS / f"{page}.md").read_text())
        if page in PAGES:
            hook = '<div class="nb-md-page-hook" aria-hidden="true"></div>'
            text = text.replace(
                hook, hook + '\n<div class="cli-guide" hidden></div>', 1
            )
        return text.encode()

    files = {
        DOCS / "pages" / f"{page}.md": page_text(page)
        for page in (*PAGES, "change_log")
    }
    files.update(
        {
            DOCS / "pages" / "cli-assets" / source.name: source.read_bytes()
            for source in sorted((DOCS / "cli-assets").iterdir())
            if source.is_file()
        }
    )
    stale = []
    for target, content in files.items():
        if not target.exists() or target.read_bytes() != content:
            stale.append(str(target.relative_to(ROOT)))
            if not check:
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(content)
    if check and stale:
        raise ValueError("Run python docs/cli_docs.py to publish: " + ", ".join(stale))
    return stale


def help_links():
    """Read actual help destinations, including nested and compatibility commands."""
    from argparse import _SubParsersAction

    from toytree.cli.main import setup_parsers

    def walk(parser, command):
        for url in re.findall(
            r"https://eaton-lab\.org/toytree/[\w/#-]+", parser.format_help()
        ):
            yield command, url
        for action in parser._actions:
            if isinstance(action, _SubParsersAction):
                for name, child in action.choices.items():
                    yield from walk(child, f"{command} {name}")

    return list(walk(setup_parsers(), "toytree"))


def check_links(site):
    """Check guide links/assets and inbound section links in the built site."""
    from functools import lru_cache
    from urllib.parse import unquote, urlsplit

    from bs4 import BeautifulSoup

    site = Path(site).resolve()
    if not (site / "command-line" / "index.html").exists():
        raise ValueError(f"Build the documentation first: {site}")

    @lru_cache(maxsize=None)
    def parsed(path):
        return BeautifulSoup(path.read_text(), "html.parser")

    errors = []
    count = 0
    for source in site.rglob("*.html"):
        # Outgoing guide links and inbound links from any published page.
        is_guide = source.parent.name in PAGES
        raw = source.read_text()
        if not is_guide and not any(f"/{page}/" in raw for page in PAGES):
            continue
        soup = parsed(source)
        article = soup.select_one("article")
        if article is None:
            continue
        for element in article.select("a[href], img[src]"):
            href = element.get("href", element.get("src"))
            url = urlsplit(href)
            if url.scheme or url.netloc:
                continue
            path = unquote(url.path)
            target = (
                (
                    (site / path.lstrip("/"))
                    if path.startswith("/")
                    else (source.parent / path)
                ).resolve()
                if path
                else source
            )
            if target.is_dir():
                target /= "index.html"
            if not is_guide and target.parent.name not in PAGES:
                continue
            count += 1
            if not target.exists():
                errors.append(f"{source.relative_to(site)}: missing {href}")
            elif url.fragment and target.suffix == ".html":
                if parsed(target).find(id=unquote(url.fragment)) is None:
                    errors.append(f"{source.relative_to(site)}: missing anchor {href}")
    # Published workflow pages are also destinations of the installed CLI help.
    for command, href in help_links():
        url = urlsplit(href)
        target = site / url.path.removeprefix("/toytree/") / "index.html"
        count += 1
        if not target.exists():
            errors.append(f"{command} --help: missing {href}")
        elif url.fragment and parsed(target).find(id=url.fragment) is None:
            errors.append(f"{command} --help: missing anchor {href}")
    if errors:
        raise ValueError("\n".join(errors))
    print(f"Checked {count} guide links, assets, incoming links, and CLI help links.")
    return count


def main():
    """Publish guides and optionally execute their shell examples."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--examples",
        action="store_true",
        help="execute guide code in clean directories",
    )
    parser.add_argument(
        "--refresh-assets",
        action="store_true",
        help="refresh downloads/figures from --examples",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="check published pages/assets without writing",
    )
    parser.add_argument(
        "--links",
        type=Path,
        metavar="site",
        help="check links in an already-built documentation site",
    )
    args = parser.parse_args()
    if args.refresh_assets and (not args.examples or args.check):
        parser.error("--refresh-assets requires --examples and excludes --check")
    if args.examples:
        with tempfile.TemporaryDirectory(prefix="toytree-cli-guides-") as temp:
            workdir = Path(temp)
            outputs = run_examples(workdir)
            if args.refresh_assets:
                refresh_assets(workdir, outputs)
    changed = publish(check=args.check)
    if args.links:
        check_links(args.links)
    print(
        f"CLI documentation {'checked' if args.check else 'published'} "
        f"({len(changed)} updates)."
    )


if __name__ == "__main__":
    main()
