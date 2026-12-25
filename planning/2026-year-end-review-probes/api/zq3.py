from common import *
logging.disable(logging.CRITICAL)
import threading, time, zmq
from pyirena.zmq import server
from pyirena.zmq.options import ServerOptions
opts = ServerOptions(bind="tcp://127.0.0.1:59865", max_message_mb=1, request_budget_s=5)
stop = server._Stopping()
th = threading.Thread(target=server.run, args=(opts, stop), daemon=True); th.start(); time.sleep(0.5)
ctx = zmq.Context.instance()
def client():
    s = ctx.socket(zmq.REQ); s.setsockopt(zmq.LINGER, 0); s.setsockopt(zmq.RCVTIMEO, 3000); s.connect("tcp://127.0.0.1:59865"); return s
s = client(); s.send_string('{"op":"ping"}'); print("ping:", s.recv_string()[:80])
big = json.dumps({"op": "open_dataset", "args": {"q": [0.001]*150000, "intensity": [1.0]*150000}})
print("request bytes", len(big))
s.send_string(big)
try: print("big:", s.recv_string()[:200])
except zmq.Again: print("big: NO REPLY within 3 s (client REQ socket now unusable)")
s.close(); s = client(); s.send_string('{"op":"ping"}'); print("ping after:", s.recv_string()[:60])
stop.requested = True; time.sleep(0.5)
