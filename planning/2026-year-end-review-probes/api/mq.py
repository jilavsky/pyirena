from common import *
logging.disable(logging.CRITICAL)
from pyirena.api import control as c
rng = np.random.default_rng(7)
q = np.geomspace(0.003, 0.3, 150); x=q*50; F=3*(np.sin(x)-x*np.cos(x))/x**3
I0 = 1e3*F**2+0.05; e=0.03*I0; I=I0+rng.normal(0,e)
def S():
    sid=c.open_dataset_from_data(q.tolist(), I.tolist(), e.tolist())["session_id"]; c.select_modeling_model(sid); c.add_population(sid); return sid
def rep(label, sid):
    r=c.run_modeling_fit(sid); ex=c.export_results(sid)
    print(label, "| fit npts/dof:", r.get("n_data"), r.get("dof"), "q:", r.get("q_min"), r.get("q_max"), "| export fit_q_range", ex["fit_q_range"], "n_fitted", ex["quality"]["n_points_fitted"], "cfg q", ex["config"].get("q_min"), ex["config"].get("q_max"), r.get("error"))
    return ex
sid=S(); print(c.set_fit_q_range(sid, 0.01, 0.1)); ex1=rep("A session range only", sid)
sid=S(); print(c.set_modeling_q_range(sid, 0.01, 0.1)); ex2=rep("B modeling range only", sid)
sid=S(); c.set_modeling_q_range(sid, 0.02, 0.05); c.set_fit_q_range(sid, 0.01, 0.1); rep("C both (mod .02-.05, sess .01-.1)", sid)
sid=S(); c.set_fit_q_range(sid, 0.01, 0.1); c.set_modeling_q_range(sid, 0.02, 0.05); rep("D both reversed order", sid)
# replay
for name, ex in (("A",ex1),("B",ex2)):
    a = c.analyze({"q": q.tolist(), "intensity": I.tolist(), "error": e.tolist()}, ex)
    print("replay", name, a.get("error"), a["analyze"]["fit_q_min"], a["analyze"]["fit_q_max"], a["quality"]["n_points_fitted"])
# other tools: does session range apply to waxs / carbon / sizes
