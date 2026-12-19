"""Deployment tests use small independent prebuilt sites, without network access."""

import importlib.util
import json
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location(
    "versioned_docs", ROOT / "docs/versioned_docs.py"
)
versions = importlib.util.module_from_spec(spec)
spec.loader.exec_module(versions)


def page(body="", anchors=()):
    return (
        '<html><head><link rel="canonical" href="https://eaton-lab.org/toytree/topic/">'
        "</head><body>"
        + body
        + "".join(f'<h2 id="{a}">{a}</h2>' for a in anchors)
        + '<script id="__config" type="application/json">'
        '{"features":["navigation.instant","navigation.instant.prefetch"]}'
        "</script></body></html>"
    )


@pytest.fixture
def inputs(tmp_path):
    legacy, current = tmp_path / "legacy", tmp_path / "current"
    for tree in (legacy, current):
        tree.mkdir()
        (tree / "index.html").write_text(page())
        (tree / "topic").mkdir()
        (tree / "topic/index.html").write_text(page(anchors=("shared",)))
        (tree / "search").mkdir()
        (tree / "search/search_index.json").write_text(
            '{"docs":[{"location":"topic/#shared"}]}'
        )
        (tree / "assets").mkdir()
        (tree / "assets/main.js").write_text("// independent theme")
    (legacy / "old").mkdir()
    (legacy / "old/index.html").write_text(page())
    (legacy / "missing").mkdir()
    (legacy / "missing/index.html").write_text(page())
    (legacy / "sitemap.xml").write_text("https://eaton-lab.org/toytree/topic/")
    (current / "new").mkdir()
    (current / "new/index.html").write_text(page(anchors=("new-anchor",)))
    (current / "reference").mkdir()
    (current / "reference/api.json").write_text(
        json.dumps(
            {
                "version": "4.0.0.dev1",
                "source_commit": "abc",
                "objects": [
                    {
                        "url": "https://eaton-lab.org/toytree/4.0/reference/#test",
                        "markdown_url": "https://eaton-lab.org/toytree/4.0/reference/test.txt",
                    }
                ],
            }
        )
    )
    (current / "llms.txt").write_text("https://eaton-lab.org/toytree/4.0/reference/")
    (current / "objects.inv").write_bytes(b"inventory")
    lock = {"commit": "a" * 40, "files": versions.hashes(legacy)}
    config = {
        "legacy": "3.x",
        "current": "4.0",
        "default": "4.0",
        "site_url": "https://eaton-lab.org/toytree",
        "page_moves": {"old/": "new/"},
    }
    return current, legacy, tmp_path / "output", config, lock


def test_complete_deployment_preserves_inputs_and_legacy_assets(inputs):
    current, legacy, output, config, lock = inputs
    before = [versions.hashes(p) for p in (current, legacy)]
    manifest = versions.assemble(*inputs)
    versions.verify_site(output, lock)
    assert before == [versions.hashes(p) for p in (current, legacy)]
    assert manifest["default"] == "4.0"
    assert manifest["versions"]["4.0"] == "4.0 — development"
    for path in ("assets/main.js", "search/search_index.json"):
        assert (output / "3.x" / path).read_bytes() == (legacy / path).read_bytes()
    assert "4.0/index.html" in (output / "index.html").read_text()
    assert "3.x/missing/index.html" in (output / "missing/index.html").read_text()
    assert "4.0/new/index.html" in (output / "old/index.html").read_text()
    old = (output / "3.x/topic/index.html").read_text()
    assert "https://eaton-lab.org/toytree/3.x/topic/" in old
    assert "../../4.0/topic/index.html" in old
    assert "navigation.instant" not in old
    assert "4.0/reference/" in (output / "llms.txt").read_text()


def test_page_mapping_and_missing_page_fallback(inputs):
    versions.assemble(*inputs)
    output = inputs[2]
    assert "../../4.0/new/index.html" in (output / "3.x/old/index.html").read_text()
    assert "../../3.x/old/index.html" in (output / "4.0/new/index.html").read_text()
    assert "../../4.0/index.html" in (output / "3.x/missing/index.html").read_text()


def test_error_page_switchers_link_to_version_homes(inputs):
    for tree in inputs[:2]:
        (tree / "404.html").write_text(page())
    inputs[4]["files"] = versions.hashes(inputs[1])
    versions.assemble(*inputs)
    for version, other in (("3.x", "4.0"), ("4.0", "3.x")):
        text = (inputs[2] / version / "404.html").read_text()
        assert '<a href="index.html" aria-current="page"' in text
        assert f'<a href="../{other}/index.html"' in text
        assert "404.htmlindex.html" not in text


def test_assembly_is_reproducible(inputs):
    first = versions.assemble(*inputs)
    args = list(inputs)
    args[2] = args[2].with_name("second")
    assert versions.assemble(*args) == first


@pytest.mark.parametrize(
    "filename", ["topic/index.html", "assets/main.js", "search/search_index.json"]
)
def test_modified_legacy_is_rejected_before_output(inputs, filename):
    (inputs[1] / filename).write_text("modified")
    with pytest.raises(ValueError, match="checksums"):
        versions.assemble(*inputs)
    assert not inputs[2].exists()


def test_missing_legacy_is_rejected(inputs):
    (inputs[1] / "index.html").unlink()
    with pytest.raises(ValueError, match="checksums"):
        versions.assemble(*inputs)


def test_wrong_api_prefix_is_rejected(inputs):
    p = inputs[0] / "reference/api.json"
    p.write_text(p.read_text().replace("/4.0/", "/"))
    with pytest.raises(ValueError, match="--site-url"):
        versions.assemble(*inputs)


@pytest.mark.parametrize("where", ["existing", "inside", "parent"])
def test_output_cannot_overwrite_inputs_or_existing_site(inputs, where):
    args = list(inputs)
    args[2] = {
        "existing": args[0],
        "inside": args[0] / "site",
        "parent": args[0].parent,
    }[where]
    with pytest.raises(ValueError, match="new directory"):
        versions.assemble(*args)


def test_symlinks_rejected(inputs):
    (inputs[0] / "link").symlink_to(inputs[1] / "index.html")
    with pytest.raises(ValueError, match="Symlink"):
        versions.assemble(*inputs)


def test_partial_site_never_becomes_output(inputs):
    (inputs[0] / "404.html").write_text("missing body and head")
    with pytest.raises(ValueError, match="Incomplete HTML"):
        versions.assemble(*inputs)
    assert not inputs[2].exists()


@pytest.mark.parametrize("version", ["4.0.0a1", "4.0.0b1", "4.0.0rc1", "4.0.0"])
def test_display_label_follows_built_package(inputs, version):
    p = inputs[0] / "reference/api.json"
    data = json.loads(p.read_text())
    data["version"] = version
    p.write_text(json.dumps(data))
    report = versions.assemble(*inputs)
    assert ("development" in report["versions"]["4.0"]) == (version != "4.0.0")


@pytest.mark.parametrize("path", ["3.x/assets/main.js", "4.0/index.html", "index.html"])
def test_post_assembly_tampering_rejected(inputs, path):
    versions.assemble(*inputs)
    (inputs[2] / path).write_text("tampered")
    with pytest.raises(ValueError, match="manifest"):
        versions.verify_site(inputs[2], inputs[4])


@pytest.mark.parametrize("value", ["../4.0", "/4.0", ".", "..", "4.0/extra"])
def test_unsafe_version_paths_rejected(inputs, value):
    inputs[3]["current"] = value
    with pytest.raises(ValueError):
        versions.assemble(*inputs)


def test_root_redirect_retains_query_and_fragment():
    text = versions.redirect("4.0/index.html")
    assert "+location.search+location.hash" in text
    assert '<a href="4.0/index.html">' in text


def test_switcher_javascript_with_shared_missing_and_malformed_fragments():
    """Execute the actual browser script against small DOM stubs when Node exists."""
    import shutil

    node = shutil.which("node")
    if not node:
        pytest.skip("Node is optional locally; browser smoke tests cover navigation")
    script = (ROOT / "docs/version_assets/switcher.js").read_text()
    harness = """const assert = require('node:assert/strict');
for (const [hash, expected] of [['#shared','#shared'], ['#gone',''], ['#%ZZ','']]) {
  global.location = {search:'?q=test', hash};
  const link = {href:'https://local/3.x/topic/',
    dataset:{versionAnchors:'["shared"]'},
    addEventListener:(_, f) => {link.click=f;}};
  global.document = {querySelectorAll:() => [link]};
  SCRIPT
  link.click();
  const target = new URL(link.href);
  assert.equal(target.hash, expected);
  assert.equal(target.search, '?q=test');
}
""".replace("SCRIPT", script)
    subprocess.run([node, "-e", harness], check=True, capture_output=True, text=True)


def test_plot_html_fragments_are_preserved_as_assets(inputs):
    fragment = inputs[1] / "plot.html"
    fragment.write_text("<div><svg>saved plot</svg></div>")
    inputs[4]["files"] = versions.hashes(inputs[1])
    versions.assemble(*inputs)
    assert (inputs[2] / "3.x/plot.html").read_bytes() == fragment.read_bytes()


def test_legacy_plot_protection_is_independent_of_output_manifest(inputs):
    (inputs[1] / "plot.html").write_text("<svg>original plot</svg>")
    inputs[4]["files"] = versions.hashes(inputs[1])
    manifest = versions.assemble(*inputs)
    (inputs[2] / "3.x/plot.html").write_text("<svg>changed plot</svg>")
    manifest["files"] = versions.hashes(inputs[2])
    manifest["files"].pop("versions.json")
    (inputs[2] / "versions.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="Legacy asset changed: plot.html"):
        versions.verify_site(inputs[2], inputs[4])


def test_fetch_legacy_uses_pinned_source_and_checksums(inputs, monkeypatch, tmp_path):
    import io
    import tarfile

    archive = io.BytesIO()
    with tarfile.open(fileobj=archive, mode="w:gz") as tar:
        for path in sorted(inputs[1].rglob("*")):
            if path.is_file():
                tar.add(
                    path, arcname="source/" + path.relative_to(inputs[1]).as_posix()
                )
    seen = []

    def fetch(url, timeout):
        seen.append(url)
        return io.BytesIO(archive.getvalue())

    monkeypatch.setattr(versions, "urlopen", fetch)
    output = tmp_path / "fetched"
    versions.fetch_legacy(output, inputs[4])
    assert versions.hashes(output) == inputs[4]["files"]
    assert inputs[4]["commit"] in seen[0]
    assert "gh-pages" not in seen[0]


@pytest.mark.parametrize("member", ["source/../escape", "/escape", "source/unlisted"])
def test_fetch_rejects_unexpected_archive_members(
    inputs, monkeypatch, tmp_path, member
):
    import io
    import tarfile

    archive = io.BytesIO()
    with tarfile.open(fileobj=archive, mode="w:gz") as tar:
        info = tarfile.TarInfo(member)
        info.size = 1
        tar.addfile(info, io.BytesIO(b"x"))
    monkeypatch.setattr(
        versions, "urlopen", lambda *a, **kw: io.BytesIO(archive.getvalue())
    )
    output = tmp_path / "fetched"
    with pytest.raises(ValueError, match="Unexpected archive member"):
        versions.fetch_legacy(output, inputs[4])
    assert not output.exists()


def test_removed_section_bookmarks_open_the_archive():
    import re
    import shutil

    node = shutil.which("node")
    if not node:
        pytest.skip("Node is optional locally")
    output = versions.redirect("../4.0/topic/", "../3.x/topic/", ("retired",))
    script = re.search(r"<script>(.*?)</script>", output).group(1)
    harness = """
const assert = require('node:assert/strict');
for (const [hash, path] of [['', '4.0'], ['#shared', '4.0'],
                          ['#retired', '3.x'], ['#%ZZ', '4.0']]) {
  let result;
  const location = {hash, search:'?q=x', replace:url=>{result=url;}};
  (function(){ SCRIPT })();
  assert.equal(result, '../'+path+'/topic/?q=x'+hash);
}
""".replace("SCRIPT", script)
    subprocess.run([node, "-e", harness], check=True, capture_output=True, text=True)
