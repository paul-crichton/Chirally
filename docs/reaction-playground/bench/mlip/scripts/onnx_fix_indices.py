"""Insert Cast(int64) on index inputs of ScatterND/GatherND/ScatterElements/GatherElements
(the exporter left int32 index tensors that the ONNX spec / onnxruntime reject)."""
import sys
import onnx
from onnx import helper, TensorProto

fn_in, fn_out = sys.argv[1], sys.argv[2]
m = onnx.load(fn_in)
g = m.graph
new_nodes, n = [], 0
for node in g.node:
    if node.op_type in ("ScatterND", "GatherND", "ScatterElements", "GatherElements"):
        idx = node.input[1]
        cname = f"{idx}__i64_{n}"
        new_nodes.append(helper.make_node("Cast", [idx], [cname], to=TensorProto.INT64,
                                          name=f"fix_cast_{n}"))
        node.input[1] = cname
        n += 1
    new_nodes.append(node)
del g.node[:]
g.node.extend(new_nodes)
onnx.checker.check_model(m)
onnx.save(m, fn_out)
print("casts inserted:", n)
