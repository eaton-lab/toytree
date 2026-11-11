"""Check built local links and notebook/page pairs in an isolated source export.

Run after building the candidate documentation, for example::

    python validation/commit_preparation/audit_docs.py /path/to/candidate

Legacy unmodified drafts are listed separately; changed canonical notebooks
must have published pages and no saved execution errors. External URLs are not
fetched. The output is a JSON report, and broken local links or changed notebook
errors produce a nonzero exit status.
"""

import argparse
from html.parser import HTMLParser
import json
from pathlib import Path
from urllib.parse import unquote, urlsplit


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = set()
        self.links = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids.add(attrs["id"])
        if tag == "a" and attrs.get("href"):
            self.links.append(attrs["href"])


def audit(root, manifest_path=None):
    site = root / "site"
    pages = {}
    for path in site.rglob("*.html"):
        page = Page()
        page.feed(path.read_text())
        pages[path.resolve()] = page
    broken = set()
    for path, page in pages.items():
        for href in page.links:
            url = urlsplit(href)
            if url.scheme or url.netloc:
                continue
            local = unquote(url.path)
            if local.startswith("/toytree/"):
                target = site / local[len("/toytree/"):]
            elif local.startswith("/"):
                target = site / local.lstrip("/")
            elif local:
                target = path.parent / local
            else:
                target = path
            if target.is_dir():
                target /= "index.html"
            target = target.resolve()
            if not target.exists():
                broken.add((str(path.relative_to(site)), href, "missing file"))
            elif url.fragment and target in pages:
                if unquote(url.fragment) not in pages[target].ids:
                    broken.add((str(path.relative_to(site)), href, "missing anchor"))

    manifest_path = manifest_path or root / "validation/commit_preparation/manifest.json"
    manifest = json.loads(manifest_path.read_text())
    changed = {
        Path(item["path"]).name for item in manifest["files"]
        if item["group"] == 13 and item["path"].startswith("docs/src/")
        and item["path"].endswith(".ipynb")
    }
    missing, errors = [], []
    notebooks = list((root / "docs/src").glob("*.ipynb"))
    for notebook in notebooks:
        if not (root / "docs/pages" / (notebook.stem + ".md")).is_file():
            missing.append(notebook.name)
        for index, cell in enumerate(json.loads(notebook.read_text())["cells"]):
            for output in cell.get("outputs", []):
                if output.get("output_type") == "error":
                    errors.append([notebook.name, index, output.get("ename")])
    return {
        "built_pages": len(pages),
        "broken_local_links": [dict(page=p, href=h, reason=r) for p, h, r in sorted(broken)],
        "source_notebooks": len(notebooks),
        "changed_notebooks": len(changed),
        "unpaired_changed_notebooks": sorted(set(missing) & changed),
        "saved_errors_changed": [item for item in errors if item[0] in changed],
        "legacy_unpaired_drafts": sorted(set(missing) - changed),
        "legacy_saved_errors": [item for item in errors if item[0] not in changed],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    result = audit(args.source.resolve(), args.manifest)
    print(json.dumps(result, indent=2))
    return int(not result["built_pages"] or bool(
        result["broken_local_links"] or result["unpaired_changed_notebooks"]
        or result["saved_errors_changed"]
    ))


if __name__ == "__main__":
    raise SystemExit(main())
