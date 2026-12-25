from common import *
logging.disable(logging.CRITICAL)
from pyirena import batch
from pyirena.api import results as R, control as c
rng = np.random.default_rng(1)
q = np.geomspace(0.001, 0.3, 200); Rg=50.; G=100.
I0 = G*np.exp(-(q*Rg)**2/3) + 1e-6*q**-4*(1-np.exp(-(q*Rg)**2/3))**2 + 0.05
e = 0.03*I0; I = I0 + rng.normal(0, e); e2 = e.copy(); e2[[10, 50, 120]] = 0.0
side = {"_pyirena_config": {"version": "1.3.1"}, "unified_fit": {"num_levels":1,"levels":[{"G":80,"Rg":40,"B":1e-6,"P":4,"fit_G":True,"fit_Rg":True,"fit_B":True}],"background":0.05,"fit_background":True}}
json.dump(side, open(W/"u3_cfg.json","w"))
for label, err in (("zero sigma at 3 points", e2), ("no errors", None)):
    f = mk("u3.h5", q, I, err)
    r = batch.fit_unified(f, W/"u3_cfg.json")
    res = r["data"]["residuals"]
    print(label, "| chi2", r["parameters"]["chi_squared"], "| returned residuals finite:", int(np.sum(np.isfinite(res))), "/", len(res), "rms", np.sqrt(np.nanmean(res[np.isfinite(res)]**2)))
    rr = R.read_unified_fit(str(f), include_arrays=True)
    fr = np.array([np.nan if v is None else v for v in rr["residuals"]], float)
    print("   file residuals non-finite:", int(np.sum(~np.isfinite(fr))), "sum(res^2) =", float(np.nansum(fr[np.isfinite(fr)]**2)), "| file chi_squared", rr["chi_squared"], "| fit_quality reduced_chi2", (rr.get("fit_quality") or {}).get("reduced_chi2"), "sigma_available", (rr.get("fit_quality") or {}).get("sigma_available"), "n_valid", (rr.get("fit_quality") or {}).get("n_valid"))
    sid = c.open_dataset(str(f))["session_id"]; c.select_model(sid); 
    for n,v in (("G_1",80),("Rg_1",40),("B_1",1e-6)): c.set_parameter_value(sid,n,v)
    c.fix_all_except(sid, ["G_1","Rg_1","B_1","background"]); x = c.run_fit(sid); gr = c.get_residuals(sid)
    print("   control chi2", x.get("chi_squared"), "resid rms", gr["summary"]["rms"], "normalised", gr["normalised"])
