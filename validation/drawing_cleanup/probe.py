"""Deterministic public-API render, geometry, export, and timing probe.

Run with an output directory argument against each checkout. SVG identifiers
are normalized in encounter order; geometry, styles, and text are retained.
"""
import inspect
import json
from pathlib import Path
import re
import statistics
import sys
import time
import xml.etree.ElementTree as ET

import numpy as np
import toyplot.svg
import toytree


def normalize_svg(canvas):
    text = ET.tostring(toyplot.svg.render(canvas), encoding='unicode')
    ids = {}
    return re.sub(r't[0-9a-f]{32}', lambda m: ids.setdefault(m[0], f'id{len(ids)}'), text)


def drawing(layout='r', ntips=12, width=650, tracks=True):
    tree = toytree.rtree.unittree(ntips, seed=42)
    canvas, axes, mark = tree.draw(layout=layout, width=width, height=450,
                                  node_sizes=4, scale_bar=layout in 'rlud')
    tree.annotate.add_node_markers(axes, size=5, color='red')
    tree.annotate.add_edges(axes, color='blue', width=1)
    tree.annotate.add_tip_markers(axes, size=5, color='orange')
    if tracks and layout != 'unrooted':
        tree.annotate.add_tip_tiles(axes, color='lightblue', depth=10, offset=20)
        tree.annotate.add_tip_bars(axes, data=np.arange(ntips), depth=30, offset=40)
    if layout in 'rlud':
        tree.annotate.add_tip_paths(axes, spans=np.arange(ntips), depth=40, offset_start=75)
    return canvas, axes, mark


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    result = {'geometry': {}, 'timing_ms': {}, 'signatures': {}}
    tree = toytree.rtree.unittree(6, seed=1)
    for name in dir(tree.annotate):
        if not name.startswith('_') and callable(getattr(tree.annotate, name, None)):
            result['signatures'][name] = str(inspect.signature(getattr(tree.annotate, name)))
    for name in ('draw',):
        result['signatures'][name] = str(inspect.signature(getattr(tree, name)))
    for layout in ('r', 'l', 'u', 'd', 'c', 'c0-180', 'unrooted'):
        for width in (420, 850):
            name = f'{layout}-{width}'
            canvas, axes, mark = drawing(layout, width=width)
            svg = normalize_svg(canvas)
            (out / f'{name}.svg').write_text(svg)
            assert normalize_svg(canvas) == svg, name
            result['geometry'][name] = {
                'ntable': mark.ntable.tolist(), 'etable': mark.etable.tolist(),
                'x': np.asarray(axes.project('x', mark.ntable[:, 0])).tolist(),
                'y': np.asarray(axes.project('y', mark.ntable[:, 1])).tolist(),
            }
    trees = toytree.mtree([toytree.rtree.unittree(8, seed=i) for i in range(3)])
    for name, kwargs in [('grid', {'shape': (2, 2), 'shared_axes': True}), ('cloud', {})]:
        canvas, _, _ = trees.draw(**kwargs) if name == 'grid' else trees.draw_cloud_tree(**kwargs)
        (out / f'{name}.svg').write_text(normalize_svg(canvas))
    for name, kwargs in [('small', {'ntips': 12, 'tracks': False}),
                         ('moderate', {'ntips': 100, 'tracks': False}),
                         ('annotations', {'ntips': 100})]:
        samples = []
        for _ in range(9):
            start = time.perf_counter()
            canvas, _, _ = drawing(**kwargs)
            normalize_svg(canvas)
            samples.append((time.perf_counter() - start) * 1000)
        result['timing_ms'][name] = {'median': statistics.median(samples[2:]), 'samples': samples[2:]}
    import cairosvg
    source = (out / 'r-850.svg').read_bytes()
    cairosvg.svg2png(bytestring=source, write_to=str(out / 'gallery.png'))
    cairosvg.svg2pdf(bytestring=source, write_to=str(out / 'gallery.pdf'))
    (out / 'results.json').write_text(json.dumps(result, indent=2))
    print(json.dumps(result['timing_ms'], indent=2))


if __name__ == '__main__':
    main()
