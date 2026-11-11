import json, time, statistics, sys
import toytree
from toytree.cli._tree_transport import serialize_tree_binary, deserialize_tree_binary

tree = toytree.rtree.unittree(128, seed=42)
tree = tree.set_node_data('rate', default=1.5, edge=True)
plain = tree.write()
annotated = tree.write(features=['rate'])
blob = serialize_tree_binary(tree)
cases = {
    'parse_plain_128': lambda: toytree.tree(plain),
    'parse_annotated_128': lambda: toytree.tree(annotated),
    'write_plain_128': lambda: tree.write(),
    'write_annotated_128': lambda: tree.write(features=['rate']),
    'native_write_128': lambda: serialize_tree_binary(tree),
    'native_read_128': lambda: deserialize_tree_binary(blob),
    'data_read_128': lambda: tree.get_node_data(),
    'data_set_128': lambda: tree.set_node_data('rate', default=2.0),
}
result = {}
for name, func in cases.items():
    for _ in range(5): func()
    samples=[]
    for _ in range(7):
        start=time.perf_counter()
        for _ in range(40): func()
        samples.append((time.perf_counter()-start)/40)
    result[name]={'median_seconds':statistics.median(samples), 'samples_seconds':samples}
print(json.dumps({'source':toytree.__file__, 'measurements':result}, indent=2))
