from common import *
from pyirena.api import control as c
from pyirena import batch
rng = np.random.default_rng(1)
q = np.geomspace(0.001, 0.3, 200)
Rg=50.; G=100.; P=4.; B=G*P/Rg**P*1.2
from pyirena.core.unified import UnifiedFitModel
I0 = G*np.exp(-(q*Rg)**2/3) + B*(__import__('scipy.special',fromlist=['erf']).erf(q*Rg/np.sqrt(6))**3/q)**P + 0.05
e = 0.03*I0; I = I0 + rng.normal(0, e)
f = mk("u1.h5", q, I, e)
o = c.open_dataset(str(f)); sid = o["session_id"]
print(c.select_model(sid, "unified_fit", nlevels=1).keys())
dump(c.get_model_parameters(sid), 1500)
c.set_parameter_value(sid, "G_1", 80); c.set_parameter_value(sid, "Rg_1", 40); c.set_parameter_value(sid,"B_1",1e-5); 
c.set_fit_q_range(sid, 0.002, 0.2)
r = c.run_fit(sid); dump(r, 2500)
ex = c.export_results(sid); dump(ex, 4000)
json.dump(ex, open(W/"u1_export.json","w"), default=str)
