"""Reproduce small and 100-million-character alignment memory/runtime checks."""

import gc
import json
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def worker(nseqs, nsites):
    """Measure operations and process peak RSS in an isolated interpreter."""
    import toytree
    from toytree.infer.src.distance.sequence_distance import _alignment

    rows = {f"t{i}": ("ACGT" * (nsites // 4)).lower() for i in range(nseqs)}
    times = {}

    def measure(name, function):
        t = time.perf_counter()
        result = function()
        times[name] = time.perf_counter() - t
        return result

    a = measure("construction", lambda rows=rows: toytree.Alignment(rows))
    del rows
    gc.collect()
    assert a.nbytes == nseqs * nsites
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "alignment.fa"
        measure("writing", lambda: a.write(path))
        b = measure("parsing", lambda: toytree.io.read_alignment(path))
        assert b.shape == a.shape
        del b
        gc.collect()
    b = measure("taxon_selection", lambda: a.select_taxa(a.names[::2]))
    del b
    gc.collect()
    b = measure("site_selection", lambda: a.select_sites(slice(None, None, 2)))
    del b
    gc.collect()
    b = measure("encoding", lambda: _alignment(a, "fractional"))
    del b
    gc.collect()
    text = measure("text_preview", lambda: repr(a))
    html = measure("html_preview", lambda: a._repr_html_())
    return dict(
        nseqs=nseqs,
        nsites=nsites,
        sequence_bytes=a.nbytes,
        seconds=times,
        peak_process_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * 1024,
        text_characters=len(text),
        html_characters=len(html),
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(worker(int(sys.argv[1]), int(sys.argv[2]))))
    else:
        records = []
        for n, m in [(10, 1000), (100, 10000), (1000, 100000)]:
            result = subprocess.run(
                [sys.executable, __file__, str(n), str(m)],
                check=True,
                capture_output=True,
                text=True,
            )
            records.append(json.loads(result.stdout))
        Path(__file__).with_name("benchmark.json").write_text(
            json.dumps(records, indent=2) + "\n"
        )
