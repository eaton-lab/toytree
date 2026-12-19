import inspect, json
import toytree
from toytree.cli._tree_transport import serialize_tree_binary, deserialize_tree_binary
api={}
for namespace in (toytree.io, toytree.data):
 for name in namespace.__all__:
  func=getattr(namespace,name)
  api[f'{namespace.__name__}.{name}']=str(inspect.signature(func))
records=[]
for size in (4,16,128):
 tree=toytree.rtree.unittree(size, seed=42)
 tree=tree.set_node_data('x', {n.idx: float(n.idx) for n in tree}, edge=True)
 records.append({'n':size, 'newick':tree.write(features=['x']),
 'rooted':tree.root('r0').write(features=['x']),
 'unrooted':tree.unroot().write(features=['x']),
 'native':deserialize_tree_binary(serialize_tree_binary(tree)).write(features=['x']),
 'data':tree.get_node_data('x').to_list()})
print(json.dumps({'api':api,'records':records}, sort_keys=True, indent=2))
