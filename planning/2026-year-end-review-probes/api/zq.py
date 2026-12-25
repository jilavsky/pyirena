import json, time
from concurrent.futures import ThreadPoolExecutor
from pyirena.zmq import server, protocol
from pyirena.zmq.options import ServerOptions
from pyirena.api import control as ctrl
import numpy as np
opts = ServerOptions(request_budget_s=1.0)
pool = ThreadPoolExecutor(max_workers=1)
q = np.geomspace(0.001,0.2,100); I = 10*np.exp(-(40*q)**2/3)+0.1
def req(**kw): 
    t=time.time(); r=json.loads(server.serve_one(json.dumps(kw).encode(), opts, pool)); 
    return round(time.time()-t,2), r.get("ok"), (r.get("error") or {}).get("code"), r.get("result")
_,_,_,a = req(op="open_dataset", args=dict(q=q.tolist(), intensity=I.tolist()))
_,_,_,b = req(op="open_dataset", args=dict(q=q.tolist(), intensity=I.tolist()))
sa, sb = a["session_id"], b["session_id"]
print(sa, sb)
# slow tool: monkeypatch a control function to sleep 3 s
orig = ctrl.set_fit_q_range
def slow(session_id, *a, **k):
    time.sleep(4); return orig(session_id, *a, **k)
ctrl.set_fit_q_range = slow
print("A slow:", req(op="call", tool="set_fit_q_range", args=dict(session_id=sa, q_min=0.01, q_max=0.1))[:3])
ctrl.set_fit_q_range = orig
# now B: quick request on the other session, immediately after

print("B close:", req(op="close_session", args=dict(session_id=sb))[:3])
print("stale:", protocol._STALE_SESSIONS)
time.sleep(4)
print("after wait, sessions:", [s.session_id for s in __import__('pyirena.api.control.session',fromlist=['x']).all_sessions()])
print("list:", req(op="list_sessions")[3])
