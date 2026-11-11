import importlib, inspect, json, sys
import toytree
for namespace in (toytree.io,toytree.data):
    for name in namespace.__all__:
        assert callable(getattr(namespace,name)), (namespace,name)
tree=toytree.tree('((a:1,b:1):1,c:2);')
tree=tree.set_node_data('p', {0:(0.2,0.8)}, metadata={'state_labels':('x','y'),'type':'probabilities'})
tree=tree.set_node_data('tag', {3: 'ab'}, edge=True, metadata={'notes':{'units':'example'}})
from toytree.io.src.transport.binary import serialize_tree_binary, deserialize_tree_binary
for result in (toytree.tree(tree.write(features=['p','tag'],include_metadata=True)),deserialize_tree_binary(serialize_tree_binary(tree))):
    assert result.feature_metadata==tree.feature_metadata
    assert result.edge_features==tree.edge_features
for old in ('parse','newick','writer','nexus','treeio','mtreeio'):
    try: importlib.import_module('toytree.io.src.'+old)
    except ModuleNotFoundError: pass
    else: raise AssertionError('old implementation present: '+old)
print(json.dumps({'source':toytree.__file__, 'public_io':toytree.io.__all__, 'public_data':toytree.data.__all__, 'optional_imports':[name for name in ('numba','scipy','torch') if name in sys.modules], 'roundtrips':'passed'}))
