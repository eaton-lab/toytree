#!/usr/bin/env python
"""Assemble independently built documentation; never publish or invoke Git.

The legacy input is a pinned, checksummed copy of the published site. Only HTML
routing and the version switcher are changed; its assets and search index remain
byte-identical. Outputs must be new directories, so a failed build cannot replace
an existing preview or archive. See VERSIONED_DOCS.md for the deployment contract.
"""

from __future__ import annotations

import argparse
import hashlib
import html
import json
import os
import re
import shutil
import tarfile
import tempfile
from html.parser import HTMLParser
from pathlib import Path, PurePosixPath
from urllib.parse import urlsplit
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent


def read_json(path):
    """Read a UTF-8 JSON file."""
    return json.loads(Path(path).read_text(encoding="utf-8"))


def hashes(root):
    """Hash regular files, rejecting symlinks rather than following them."""
    result = {}
    for path in sorted(Path(root).rglob("*")):
        if path.is_symlink():
            raise ValueError(f"Symlink in site: {path}")
        if path.is_file():
            digest = hashlib.sha256()
            with path.open("rb") as stream:
                for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(chunk)
            result[path.relative_to(root).as_posix()] = digest.hexdigest()
    return result


def verify_legacy(root, lock):
    """Require every published file and reject extra or modified files."""
    if hashes(root) != lock["files"]:
        raise ValueError("Legacy files differ from the pinned published-site checksums")


def validate_config(config):
    """Keep version directories and production URLs unambiguous."""
    for key in ("legacy", "current"):
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", config[key]):
            raise ValueError("Version must be one safe directory name")
    if config["legacy"] == config["current"] or config["default"] != config["current"]:
        raise ValueError("Default must select the distinct current version")
    parsed = urlsplit(config["site_url"])
    if parsed.scheme != "https" or not parsed.netloc or parsed.query or parsed.fragment:
        raise ValueError("site_url must be an HTTPS base URL")
    for old, new in config.get("page_moves", {}).items():
        for value in (old, new):
            if (
                value.startswith("/")
                or ".." in PurePosixPath(value).parts
                or "\\" in value
            ):
                raise ValueError("Page mappings must be relative paths")


def fetch_legacy(output, lock):
    """Download a bounded archive and verify each file before accepting it."""
    output = Path(output).resolve()
    if output.exists():
        raise ValueError("Download output must not already exist")
    output.parent.mkdir(parents=True, exist_ok=True)
    # Pin the source revision, not gh-pages, which will change after deployment.
    if not re.fullmatch(r"[0-9a-f]{40}", lock["commit"]):
        raise ValueError("Legacy source must be a full Git commit SHA")
    url = f"https://codeload.github.com/eaton-lab/toytree/tar.gz/{lock['commit']}"
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        stage = Path(temporary)
        archive = stage / "source.tar.gz"
        with urlopen(url, timeout=60) as response, archive.open("wb") as stream:
            size = 0
            while chunk := response.read(1024 * 1024):
                size += len(chunk)
                if size > 100 * 1024 * 1024:
                    raise ValueError("Unexpectedly large legacy archive")
                stream.write(chunk)
        tree = stage / "site"
        tree.mkdir()
        seen = set()
        total = 0
        with tarfile.open(archive) as source:
            for member in source:
                parts = PurePosixPath(member.name).parts
                if member.isdir():
                    continue
                name = PurePosixPath(*parts[1:]).as_posix()
                if (
                    not member.isfile()
                    or name not in lock["files"]
                    or name in seen
                    or ".." in parts
                    or member.name.startswith("/")
                ):
                    raise ValueError(f"Unexpected archive member: {member.name}")
                total += member.size
                if total > 200 * 1024 * 1024:
                    raise ValueError("Unexpectedly large expanded legacy archive")
                seen.add(name)
                target = tree / name
                target.parent.mkdir(parents=True, exist_ok=True)
                with source.extractfile(member) as src, target.open("wb") as dst:
                    shutil.copyfileobj(src, dst, length=1024 * 1024)
        verify_legacy(tree, lock)
        tree.rename(output)


class Page(HTMLParser):
    """Collect actual HTML IDs for version-aware fragment navigation."""

    def __init__(self, text):
        super().__init__(convert_charrefs=True)
        self.anchors = []
        self.feed(text)

    def handle_starttag(self, tag, attrs):
        """Retain IDs and older named anchors."""
        for name, value in attrs:
            if value and (name == "id" or (tag == "a" and name == "name")):
                self.anchors.append(value)


def pages(root):
    """Map navigable page URLs to their fragments."""
    return {
        path.relative_to(root).as_posix().removesuffix("index.html"): Page(
            path.read_text(encoding="utf-8")
        ).anchors
        for path in sorted(root.rglob("index.html"))
    }


def destination(page, source, target, inventories, config):
    """Prefer a reviewed page move, then the same path, then the version home."""
    moves = config.get("page_moves", {})
    if source == config["current"]:
        moves = {value: key for key, value in moves.items()}
    moved = moves.get(page, page)
    return moved if moved in inventories[target] else ""


def relative_url(source_file, target):
    """Return a relative URL valid under any hosting prefix."""
    return os.path.relpath(target, Path(source_file).parent).replace(os.sep, "/")


def inject(text, relative_file, version, inventories, config):
    """Add navigation and relocate legacy absolute URLs, preserving page content."""
    base = config["site_url"].rstrip("/")
    if version == config["legacy"]:
        # Canonicals, social URLs and any absolute internal links follow the archive.
        text = text.replace(base + "/", base + "/" + version + "/")
        prefix = urlsplit(base).path.rstrip("/") + "/"
        text = re.sub(
            r'((?:href|src|action)=["\'])' + re.escape(prefix),
            lambda m: m[1] + prefix + version + "/",
            text,
        )

    # Full navigation keeps both independent themes' search/configuration scoped
    # to their own version and refreshes the switcher's per-page fallback links.
    def scoped_config(match):
        settings = json.loads(match[2])
        settings["features"] = [
            f
            for f in settings.get("features", [])
            if not f.startswith("navigation.instant")
        ]
        return match[1] + json.dumps(settings) + match[3]

    text = re.sub(
        r'(<script id="__config"[^>]*>)(.*?)(</script>)',
        scoped_config,
        text,
        flags=re.DOTALL,
    )
    # Error pages have no counterpart in the page inventory: link to each home.
    page = (
        "" if relative_file == "404.html" else relative_file.removesuffix("index.html")
    )
    source = f"{version}/{relative_file}"
    links = []
    for other in (config["current"], config["legacy"]):
        target_page = (
            destination(page, version, other, inventories, config)
            if other != version
            else page
        )
        target = f"{other}/{target_page}index.html"
        href = relative_url(source, target)
        anchors = inventories[other].get(target_page, [])
        attr = ' aria-current="page"' if other == version else ""
        links.append(
            f'<a href="{html.escape(href, quote=True)}"{attr} '
            f'data-version-anchors="{html.escape(json.dumps(anchors), quote=True)}">'
            f'{html.escape(config["labels"][other])}</a>'
        )
    notice = (
        "Development documentation; APIs may change."
        if config["development"] and version == config["current"]
        else "Archived documentation for toytree 3.x."
        if version == config["legacy"]
        else "Documentation for toytree 4.0."
    )
    banner = (
        '<aside class="toytree-versions" aria-label="Documentation version"><span>'
        + notice
        + '</span><nav aria-label="Choose documentation version">'
        + " · ".join(links)
        + "</nav></aside>"
    )
    css = relative_url(source, "_versions/switcher.css")
    js = relative_url(source, "_versions/switcher.js")
    if "</head>" not in text or "</body>" not in text:
        raise ValueError(f"Incomplete HTML page: {source}")
    text = text.replace("</head>", f'<link rel="stylesheet" href="{css}">\n</head>', 1)
    return text.replace("</body>", banner + f'<script src="{js}"></script>\n</body>', 1)


def redirect(href, legacy_href=None, legacy_only_anchors=()):
    """Keep removed sections reachable through their original bookmarked URLs."""
    escaped = html.escape(href, quote=True)
    target = json.dumps(href).replace("<", "\\u003c")
    fallback = ""
    alternative = ""
    if legacy_href is not None:
        anchors = json.dumps(sorted(legacy_only_anchors)).replace("<", "\\u003c")
        legacy = json.dumps(legacy_href).replace("<", "\\u003c")
        fallback = (
            'let fragment="";'
            "try{fragment=decodeURIComponent(location.hash.slice(1))}catch(_){}"
            f"if({anchors}.includes(fragment))target={legacy};"
        )
        alternative = (
            f'<p><a href="{html.escape(legacy_href, quote=True)}">'
            "Archived 3.x page</a>.</p>"
        )
    return (
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        "<title>toytree documentation</title>"
        f'<link rel="canonical" href="{escaped}">'
        f'<p>Continue to <a href="{escaped}">toytree documentation</a>.</p>'
        + alternative
        + f"<script>let target={target};"
        + fallback
        + "location.replace(target+location.search+location.hash)</script></html>"
    )


def assemble(current, legacy, output, config, lock):
    """Build a complete deployable site in staging, then atomically rename it."""
    validate_config(config)
    current, legacy, output = map(
        lambda p: Path(p).resolve(), (current, legacy, output)
    )
    if output.exists() or any(
        output.is_relative_to(p) or p.is_relative_to(output) for p in (current, legacy)
    ):
        raise ValueError("Output must be a new directory separate from both inputs")
    verify_legacy(legacy, lock)
    current_hashes = hashes(current)
    api = read_json(current / "reference/api.json")
    current_base = config["site_url"].rstrip("/") + "/" + config["current"] + "/"
    if (
        not api["version"].startswith("4.")
        or not api["objects"]
        or not all(
            obj["url"].startswith(current_base)
            and obj["markdown_url"].startswith(current_base)
            for obj in api["objects"]
        )
    ):
        raise ValueError("Build the 4.0 input with --site-url ending in /4.0/ first")
    # Release classification is derived from the built package, not a UI option.
    config = dict(config)
    config["development"] = bool(re.search(r"(?:dev|a|b|rc)\d", api["version"]))
    config["labels"] = {
        config["legacy"]: "3.x — legacy",
        config["current"]: "4.0 — development" if config["development"] else "4.0",
    }
    inventories = {config["current"]: pages(current), config["legacy"]: pages(legacy)}
    if any("" not in value for value in inventories.values()):
        raise ValueError("Each version must have a home page")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        stage = Path(temporary) / "site"
        stage.mkdir()
        changes = {}
        for version, root in ((config["legacy"], legacy), (config["current"], current)):
            dest = stage / version
            shutil.copytree(root, dest)
            # Build markers are local tooling state, not website content.
            (dest / ".generated-by-toytree-docs").unlink(missing_ok=True)
            for path in sorted(dest.rglob("*.html")):
                # Standalone plot fragments are assets, not documentation pages.
                if path.name not in ("index.html", "404.html"):
                    continue
                rel = path.relative_to(dest).as_posix()
                text = path.read_text(encoding="utf-8")
                # Full documentation pages get navigation; plot fragments stay intact.
                path.write_text(
                    inject(text, rel, version, inventories, config), encoding="utf-8"
                )
            if version == config["legacy"]:
                # Search locations are relative in the frozen MkDocs artifact.
                # Relocate sitemap URLs as well; it has a gzip companion.
                import gzip

                sitemap = dest / "sitemap.xml"
                if sitemap.exists():
                    old = config["site_url"].rstrip("/") + "/"
                    sitemap.write_text(
                        sitemap.read_text().replace(old, old + version + "/")
                    )
                    if (dest / "sitemap.xml.gz").exists():
                        (dest / "sitemap.xml.gz").write_bytes(
                            gzip.compress(sitemap.read_bytes(), mtime=0)
                        )
                after = hashes(dest)
                changes = {
                    name: {"before": digest, "after": after.get(name)}
                    for name, digest in lock["files"].items()
                    if digest != after.get(name)
                }
        assets = stage / "_versions"
        assets.mkdir()
        for name in ("switcher.css", "switcher.js"):
            shutil.copyfile(HERE / "version_assets" / name, assets / name)
        # Preserve old bookmarked paths. Legacy-only pages stay in the archive.
        for page in sorted(set().union(*[set(p) for p in inventories.values()])):
            moved = config.get("page_moves", {}).get(page, page)
            version = (
                config["current"]
                if moved in inventories[config["current"]]
                else config["legacy"]
            )
            target_page = moved if version == config["current"] else page
            path = stage / page / "index.html"
            if path.exists():
                raise ValueError(
                    f"Root redirect collides with a version directory: {page}"
                )
            path.parent.mkdir(parents=True, exist_ok=True)
            legacy_href = None
            retired_anchors = ()
            if version == config["current"] and page in inventories[config["legacy"]]:
                legacy_href = relative_url(
                    page + "index.html", f"{config['legacy']}/{page}index.html"
                )
                retired_anchors = set(inventories[config["legacy"]][page]) - set(
                    inventories[config["current"]][target_page]
                )
            path.write_text(
                redirect(
                    relative_url(
                        page + "index.html", f"{version}/{target_page}index.html"
                    ),
                    legacy_href,
                    retired_anchors,
                ),
                encoding="utf-8",
            )
        # Unversioned machine entry points advertise the current version's URLs.
        for name in ("llms.txt", "objects.inv"):
            shutil.copyfile(current / name, stage / name)
        (stage / ".nojekyll").touch()
        (stage / "404.html").write_text(
            '<!doctype html><html lang="en"><title>Page not found</title>'
            '<h1>Page not found</h1><p>Choose <a href="'
            + urlsplit(config["site_url"]).path.rstrip("/")
            + '/4.0/">4.0</a> or <a href="'
            + urlsplit(config["site_url"]).path.rstrip("/")
            + '/3.x/">3.x</a> documentation.</p></html>'
        )
        manifest = {
            "schema": 1,
            "default": config["default"],
            "versions": config["labels"],
            "legacy_commit": lock["commit"],
            "legacy_input": lock["files"],
            "legacy_changes": changes,
            "current_input": current_hashes,
            "package_version": api["version"],
            "source_commit": api.get("source_commit"),
            "files": hashes(stage),
        }
        (stage / "versions.json").write_text(json.dumps(manifest, indent=2) + "\n")
        verify_site(stage, lock)
        stage.rename(output)
    return manifest


def verify_site(site, lock):
    """Reject incomplete/tampered deployments or modifications to legacy assets."""
    site = Path(site)
    manifest = read_json(site / "versions.json")
    actual = hashes(site)
    actual.pop("versions.json")
    if actual != manifest["files"] or manifest["default"] != "4.0":
        raise ValueError("Deployment file manifest or default does not match")
    if (
        manifest["legacy_commit"] != lock["commit"]
        or manifest["legacy_input"] != lock["files"]
    ):
        raise ValueError("Deployment uses an unapproved legacy archive")
    archived = hashes(site / "3.x")
    if set(archived) != set(lock["files"]):
        raise ValueError("Legacy archive lost or gained files")
    for name, digest in lock["files"].items():
        if PurePosixPath(name).name not in ("index.html", "404.html") and name not in (
            "sitemap.xml",
            "sitemap.xml.gz",
        ):
            if archived[name] != digest:
                raise ValueError(f"Legacy asset changed: {name}")
    for name in (
        "4.0/index.html",
        "3.x/index.html",
        "index.html",
        "_versions/switcher.js",
    ):
        if not (site / name).is_file():
            raise ValueError(f"Missing deployment entry point: {name}")


def main():
    """Fetch, assemble, or verify artifacts without a publication command."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    fetch = sub.add_parser("fetch-legacy")
    fetch.add_argument("--output", required=True, type=Path)
    build = sub.add_parser("assemble")
    for arg in ("current", "legacy", "output"):
        build.add_argument("--" + arg, required=True, type=Path)
    verify = sub.add_parser("verify")
    verify.add_argument("site", type=Path)
    args = parser.parse_args()
    lock = read_json(HERE / "legacy-docs-lock.json")
    if args.command == "fetch-legacy":
        fetch_legacy(args.output, lock)
    elif args.command == "assemble":
        result = assemble(
            args.current,
            args.legacy,
            args.output,
            read_json(HERE / "versions.json"),
            lock,
        )
        print(
            f"Assembled {len(result['files'])} files; default {result['default']}; "
            f"legacy {result['legacy_commit']}"
        )
    else:
        verify_site(args.site, lock)
        print("Deployment checksums and legacy preservation verified")


if __name__ == "__main__":
    main()
