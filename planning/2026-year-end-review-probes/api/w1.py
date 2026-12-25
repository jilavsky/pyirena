from common import *
from pyirena.api import control as c
from pyirena import batch
logging.disable(logging.CRITICAL)
rng = np.random.default_rng(5)
q = np.linspace(1.0, 3.0, 800)
def g(q0, a, w): return a*np.exp(-0.5*((q-q0)/(w/2.3548))**2)
I0 = 5 + 2*q + g(1.5, 100, 0.03) + g(2.2, 60, 0.04)
e = np.sqrt(I0)*0.3; I = I0 + rng.normal(0, e)
f = mk("w1.h5", q, I, e)
sec = {"bg_shape": "Linear", "peaks": [], "peak_find": {"prominence": 0.05, "min_fwhm": 0.005, "max_fwhm": 0.3, "min_distance": 0.02}, "q_min": 1.0, "q_max": 3.0}
cfg = {"_pyirena_config": {"version":"1.3.1"}, "waxs_peakfit": sec}
json.dump(cfg, open(W/"w_cfg.json","w"))
r = batch.fit_waxs(f, W/"w_cfg.json", save_to_nexus=False)
print("batch:", r.get("success"), "n peaks", len(r.get("peaks", [])), r.get("reduced_chi2"))
a = c.analyze({"q": q.tolist(), "intensity": I.tolist(), "error": e.tolist()}, cfg)
print("analyze:", a.get("error"), a.get("quality", {}).get("reduced_chi_squared"), a.get("quality",{}).get("success"))
print(json.dumps(a.get("results"), default=str)[:600]); print(a.get("analyze",{}).get("notes"))
