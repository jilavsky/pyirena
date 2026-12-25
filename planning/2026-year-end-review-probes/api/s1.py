from common import *
import shutil, h5py
from pyirena import batch
from pyirena.api import control as c
from pyirena.io._nxcansas_common import append_dql
rng = np.random.default_rng(2)
q = np.geomspace(0.002, 0.1, 120); Rg=40.
I0 = 50*np.exp(-(q*Rg)**2/3)+0.0; e=0.02*I0+1e-6; I=I0+rng.normal(0,e)
f = mk("s1.h5", q, I, e)
cfg = {"_pyirena_config": {"version":"1.3.1"}, "simple_fits": {"model":"Guinier","q_min":0.002,"q_max":0.03}}
json.dump(cfg, open(W/"s_cfg.json","w"))
r = batch.fit_simple_from_config(f, W/"s_cfg.json"); print("h5:", r["success"], r["params"], r.get("reduced_chi2"))
with h5py.File(f) as h: print("saved groups:", list(h["entry"].keys()))
# extension: .nxs and .hdf copies
for ext in (".nxs", ".hdf", ".H5", ".hdf5"):
    g = W/("s1copy"+ext); shutil.copy(mk("tmp.h5", q, I, e), g)
    r = batch.fit_simple_from_config(g, W/"s_cfg.json")
    with h5py.File(g) as h: has = "simple_fit_results" in h["entry"]
    mcfg = {"_pyirena_config": {"version":"1.3.1"}, "modeling": {}}
    print(ext, "simple success", r["success"], "saved:", has)
# text
t = W/"s1.dat"; np.savetxt(t, np.c_[q,I,e])
for p in W.glob("s1_NX.h5"): p.unlink()
r = batch.fit_simple_from_config(t, W/"s_cfg.json"); print("dat simple:", r["success"], [p.name for p in W.glob("s1*")])
for p in W.glob("s1*.h5"):
    with h5py.File(p) as h: print(p.name, list(h["entry"].keys()))
