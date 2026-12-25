from common import *
from pyirena.api import control as c
from pyirena.api._json import is_strict_json
logging.disable(logging.CRITICAL)
rng = np.random.default_rng(3)
q = np.geomspace(0.002, 0.5, 150)
I0 = 50*np.exp(-(q*40)**2/3) + 1e-6*q**-4 + 0.02
e = 0.03*I0; I = I0 + rng.normal(0, e)
def S(): return c.open_dataset_from_data(q.tolist(), I.tolist(), e.tolist())["session_id"]
def bad(o, path=""):
    out=[]
    if isinstance(o, dict):
        for k,v in o.items(): out+=bad(v, path+"/"+str(k))
    elif isinstance(o,(list,tuple)):
        for i,v in enumerate(o): out+=bad(v, path+f"[{i}]")
        if len(out)>3: out=out[:3]
    elif isinstance(o,float) and not np.isfinite(o): out.append((path,o))
    elif not isinstance(o,(str,int,float,bool,type(None))): out.append((path,type(o).__name__))
    return out
sid=S(); c.select_carbon_model(sid)
r=c.remove_carbon_peak(sid,0); print("remove_carbon_peak", bad(r)[:5])
r=c.list_carbon_peaks(sid); print("list_carbon_peaks", bad(r)[:5])
r=c.get_carbon_config(sid); print("get_carbon_config", bad(r)[:5])
sid=S(); c.select_sizes_model(sid); c.set_size_grid(sid,10,500,40); r=c.run_sizes_fit(sid); print("sizes fit", bad(r)[:5], r.get("chi_squared"), r.get("error"))
print("get_chi_squared on sizes:", c.get_chi_squared(sid))
sid=S(); r=c.set_fit_q_range(sid, q_min=float("nan")); print("set_fit_q_range nan:", r); c.select_model(sid,"unified_fit",1); r=c.run_fit(sid); print({k:r.get(k) for k in ("error","code","chi_squared","n_points")})
sid=S(); c.select_sizes_model(sid); print(c.set_size_grid(sid, r_min=float("nan")).get("error")); print(bad(c.get_sizes_config(sid)))
sid=S(); c.select_modeling_model(sid); c.add_population(sid); r=c.set_modeling_background(sid, value=float("nan")); print("mod bg nan", r.get("error"), bad(r))
