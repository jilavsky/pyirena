from common import *
logging.disable(logging.CRITICAL)
from pyirena.zmq import protocol
from pyirena.zmq.options import ServerOptions
q = np.geomspace(0.001,0.2,100); I = 10*np.exp(-(40*q)**2/3)+0.1
def req(opts, **kw): return json.loads(protocol.handle_request(json.dumps(kw), opts))
for opts in (ServerOptions(allow_images=True), ServerOptions()):
    r = req(opts, op="open_dataset", args=dict(q=q.tolist(), intensity=I.tolist())); sid = r["result"]["session_id"]
    req(opts, op="call", tool="select_model", args=dict(session_id=sid))
    r = req(opts, op="call", tool="get_fit_image", args=dict(session_id=sid))
    print(opts.profile, r["ok"], (r.get("error") or {}).get("code"), {k: (v if k!="image_base64" else f"<{len(v)} b64>") for k,v in (r.get("result") or {}).items()})
opts = ServerOptions()
print(req(opts, op="open_dataset", args=dict(q=q.tolist(), intensity=I.tolist(), bogus=1))["error"])
print(req(opts, op="open_dataset", args=dict(q="abc", intensity=I.tolist()))["error"])
print(req(opts, op="call", tool={"a":1}, args={})["error"])
print(req(opts, op="call", tool="get_residuals", args=dict(session_id=sid))["error"])
print(req(opts, op="call", tool="list_compound_library")["result"])
print(req(opts, op="call", tool="analyze", args=dict(data=dict(q=q.tolist(), intensity=I.tolist()), config={"tool":"unified_fit","model":{"num_levels":1}}))["ok"])
# huge image
r = req(ServerOptions(allow_images=True), op="call", tool="get_fit_image", args=dict(session_id=sid, width=-5, height=0)); print(r["ok"], r.get("error"))
