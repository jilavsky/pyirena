from common import *
logging.disable(logging.CRITICAL)
import h5py
from pyirena import batch
rng = np.random.default_rng(5)
q = np.linspace(1.0, 3.0, 400); I0 = 5 + 2*q + 100*np.exp(-0.5*((q-1.5)/0.02)**2); e = np.sqrt(I0)*0.3; I = I0 + rng.normal(0, e)
for p in W.glob("b1*"): p.unlink()
np.savetxt(W/"b1.dat", np.c_[q, I, e])
cfg = {"_pyirena_config": {"version":"1.3.1"},
       "waxs_peakfit": {"bg_shape":"Linear","peaks":[],"peak_find":{"prominence":0.3,"min_fwhm":0.005,"max_fwhm":0.3,"min_distance":0.05},"q_min":1.0,"q_max":3.0},
       "modeling": {"populations":[{"pop_type":"size_dist","enabled":True}]},
       "unified_fit": {"num_levels":1,"levels":[{"G":100,"Rg":2,"B":1,"P":4,"fit_G":True}]}}
json.dump(cfg, open(W/"b1_cfg.json","w"))
r = batch.fit_pyirena(W/"b1.dat", W/"b1_cfg.json")
for t, x in r["results"].items(): print(t, "success:", None if x is None else x.get("success"), "output_file:", None if x is None else x.get("output_file", "<no key>"))
for p in sorted(W.glob("b1*.h5")):
    with h5py.File(p) as h: print(p.name, [k for k in h["entry"].keys()])
