from common import *
from pyirena.api import control as c
logging.disable(logging.CRITICAL)
rng = np.random.default_rng(3)
q = np.geomspace(0.002, 0.5, 150)
I0 = 50*np.exp(-(q*40)**2/3) + 1e-6*q**-4 + 0.02
e = 0.03*I0; I = I0 + rng.normal(0, e)
f = mk("sw.h5", q, I, e)
def S(): return c.open_dataset(str(f))["session_id"]
def tryc(label, fn, *a, **k):
    try:
        r = fn(*a, **k); print(label, "->", {kk: (vv if not isinstance(vv,(list,dict)) else type(vv).__name__) for kk,vv in list(r.items())[:8]})
        return r
    except Exception as ex: print(label, "RAISED", type(ex).__name__, str(ex)[:120])
# 1 unified run/save on a sizes session
sid=S(); c.select_sizes_model(sid); c.set_size_grid(sid,10,500,40); c.run_sizes_fit(sid)
tryc("run_fit on sizes session", c.run_fit, sid)
tryc("save_fit on sizes session", c.save_fit, sid, str(W/"sw_out1.h5"))
# 2 model switch keeps last fit
sid=S(); c.select_simple_model(sid,"Guinier"); c.set_fit_q_range(sid,0.002,0.03); r=c.run_simple_fit(sid); print("simple chi2", r.get("chi_squared"), r.get("reduced_chi_squared"))
c.select_model(sid,"unified_fit",1)
print("summary after switch:", c.get_session_summary(sid))
tryc("get_chi_squared after switch", c.get_chi_squared, sid)
tryc("save_fit (unified, never fitted)", c.save_fit, sid, str(W/"sw_out2.h5"))
tryc("export_results after switch", c.export_results, sid)
from pyirena.api import results
if (W/"sw_out2.h5").exists():
    rr = results.read_unified_fit(str(W/"sw_out2.h5")); print("file:", rr.get("found"), rr.get("chi_squared"), rr.get("levels"))
# reverse: unified fit then switch to sizes, save sizes
sid=S(); c.select_model(sid,"unified_fit",1); c.run_fit(sid); c.select_sizes_model(sid)
tryc("get_sizes_results after switch", c.get_sizes_results, sid)
tryc("save_sizes_fit after switch", c.save_sizes_fit, sid, str(W/"sw_out3.h5"))
sid=S(); c.select_model(sid,"unified_fit",1); c.run_fit(sid); c.select_modeling_model(sid); c.add_population(sid)
tryc("get_modeling_results after switch", c.get_modeling_results, sid)
tryc("save_modeling_fit after switch", c.save_modeling_fit, sid, str(W/"sw_out4.h5"))
tryc("export_results", c.export_results, sid)
sid=S(); c.select_model(sid,"unified_fit",1); c.run_fit(sid); c.select_waxs_model(sid)
tryc("save_waxs_fit after switch", c.save_waxs_fit, sid, str(W/"sw_out5.h5"))
sid=S(); c.select_model(sid,"unified_fit",1); c.run_fit(sid); c.select_simple_model(sid)
tryc("save_simple_fit after switch", c.save_simple_fit, sid, str(W/"sw_out6.h5"))
sid=S(); c.select_model(sid,"unified_fit",1); c.run_fit(sid); c.select_carbon_model(sid)
tryc("save_carbon_fit after switch", c.save_carbon_fit, sid, str(W/"sw_out7.h5"))
