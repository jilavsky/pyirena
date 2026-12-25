from common import *
logging.disable(logging.CRITICAL)
from pyirena.api import control as c
rng = np.random.default_rng(7)
q = np.linspace(0.5, 3.0, 400)
I0 = 5 + 100*np.exp(-0.5*((q-1.7)/0.05)**2) + 20/q**2; e=0.02*I0; I=I0+rng.normal(0,e)
def S(): return c.open_dataset_from_data(q.tolist(), I.tolist(), e.tolist())["session_id"]
sid=S(); c.select_carbon_model(sid); c.set_fit_q_range(sid, 1.0, 2.0); r=c.run_carbon_fit(sid); ex=c.export_results(sid)
print("carbon:", r.get("error"), {k: r.get(k) for k in ("n_points","n_data","dof","q_min","q_max")}, ex.get("fit_q_range"), ex.get("quality",{}).get("n_points_fitted"))
sid=S(); c.select_waxs_model(sid); c.add_waxs_peak(sid, 1.7, fwhm=0.1); c.set_fit_q_range(sid, 1.0, 2.0); r=c.run_waxs_fit(sid); ex=c.export_results(sid)
print("waxs:", r.get("error"), {k: r.get(k) for k in ("n_points","n_data","dof","q_min","q_max")}, ex.get("fit_q_range"), ex.get("quality",{}).get("n_points_fitted"))
