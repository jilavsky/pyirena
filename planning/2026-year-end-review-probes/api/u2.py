from common import *
from pyirena.api import control as c
from pyirena import batch
import h5py
ex = json.load(open(W/"u1_export.json"))
from pyirena.io.hdf5 import readGenericNXcanSAS
d = readGenericNXcanSAS(str(W), "u1.h5")
q, I, e = d["Q"], d["Intensity"], d["Error"]
# perturbed start so the fits must move
cfg = json.loads(json.dumps(ex["config"])); cfg["levels"][0]["G"]=70; cfg["levels"][0]["Rg"]=42
ex2 = dict(ex); ex2["config"]=cfg
a = c.analyze({"q": q.tolist(), "intensity": I.tolist(), "error": e.tolist()}, ex2)
print("analyze:", a.get("error"), a["quality"]["chi_squared"], a["quality"]["n_points_fitted"], [(p["name"], p["value"]) for p in a["results"]["parameters"][:4]], a["analyze"])
# batch: export reply directly
json.dump(ex2, open(W/"cfg_reply.json","w"))
import shutil
shutil.copy(W/"u1.h5", W/"u1b.h5")
r = batch.fit_unified(W/"u1b.h5", W/"cfg_reply.json")
print("batch with export reply:", None if r is None else r["parameters"])
side = {"_pyirena_config": {"file_type": "pyIrena Configuration File", "version": "1.3.1"}, "unified_fit": dict(cfg, cursor_left=0.002, cursor_right=0.2)}
json.dump(side, open(W/"cfg_side.json","w"))
r = batch.fit_unified(W/"u1b.h5", W/"cfg_side.json")
print("batch sidecar:", r["success"], r["parameters"]["chi_squared"], len(r["data"]["Q_fit"]), r["parameters"]["levels"][0], r["output_file"])
# residuals length
print(len(r["data"]["residuals"]))
from pyirena.api import results
rr = results.read_unified_fit(str(W/"u1b.h5"), include_arrays=False)
dump(rr, 2500)
