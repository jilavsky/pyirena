from common import *
import sys
logging.disable(logging.CRITICAL)
from pyirena.api import control as c, results as R
from pyirena.api._json import is_strict_json
rng = np.random.default_rng(7)
def flat(o, pre=""):
    out={}
    if isinstance(o, dict):
        for k,v in o.items(): out.update(flat(v, pre+"/"+str(k)))
    elif isinstance(o, list):
        if len(o)<=6 and all(isinstance(x,(dict,list)) for x in o):
            for i,x in enumerate(o): out.update(flat(x, pre+f"[{i}]"))
        else: out[pre]=f"list[{len(o)}]" if len(o)>6 else o
    else: out[pre]=o
    return out
def show(label, o, filt=None, maxn=70):
    print("---", label, "strict:", is_strict_json(o)); n=0
    for k,v in flat(o).items():
        if filt is None or any(f in k.lower() for f in filt):
            print("   ", k, "=", str(v)[:110]); n+=1
            if n>maxn: break
q = np.geomspace(0.003, 0.3, 150)
# sphere R=50 dilute
x = q*50; F = 3*(np.sin(x)-x*np.cos(x))/x**3
I0 = 1e3*F**2 + 0.05; e = 0.03*I0; I = I0 + rng.normal(0,e)
f = mk("rt.h5", q, I, e)
which = sys.argv[1] if len(sys.argv)>1 else "sizes"
import sys
which = sys.argv[1]
sid = c.open_dataset(str(f))["session_id"]
if which=="sizes":
    c.select_sizes_model(sid, "maxent"); c.set_size_grid(sid, 10, 200, 60); c.set_background(sid, background=0.05); c.set_fit_q_range(sid, 0.004, 0.25)
    r = c.run_sizes_fit(sid); show("run", r)
    show("results", c.get_sizes_results(sid))
    sv = c.save_sizes_fit(sid, str(W/"rt_sizes.h5")); show("save", sv)
    show("read", R.read_size_distribution(str(W/"rt_sizes.h5")))
    show("export", c.export_results(sid), ["quality","results","fit_q"])
if which=="simple":
    c.select_simple_model(sid, "Sphere"); show("params", c.get_simple_parameters(sid)); c.set_fit_q_range(sid, 0.004, 0.25)
    r = c.run_simple_fit(sid, n_mc_runs=5, random_seed=1); show("run", r)
    sv = c.save_simple_fit(sid, str(W/"rt_simple.h5")); show("save", sv)
    show("read", R.read_simple_fit(str(W/"rt_simple.h5")))
    show("export", c.export_results(sid), ["quality","results","fit_q","uncert","fixed"])
if which=="modeling":
    c.select_modeling_model(sid); c.add_population(sid); show("pop", c.get_population_parameters(sid, 0))
    r = c.run_modeling_fit(sid); show("run", r)
    sv = c.save_modeling_fit(sid, str(W/"rt_mod.h5")); show("save", sv)
    show("read", R.read_modeling(str(W/"rt_mod.h5")))
    show("export", c.export_results(sid), ["quality","results","fit_q","uncert"])
