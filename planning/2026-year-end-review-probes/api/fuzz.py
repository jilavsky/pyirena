from common import *
import itertools, traceback, math, collections, sys
from pyirena.api import dispatch as d
from pyirena.api import control as c
from pyirena.api._json import is_strict_json
logging.disable(logging.CRITICAL)
rng = np.random.default_rng(3)
q = np.geomspace(0.002, 0.5, 150)
I0 = 50*np.exp(-(q*40)**2/3) + 1e-6*q**-4 + 0.02
e = 0.03*I0; I = I0 + rng.normal(0, e)
def newsess(kind, fit):
    sid = c.open_dataset_from_data(q.tolist(), I.tolist(), e.tolist())["session_id"]
    if kind=="unified": c.select_model(sid,"unified_fit",1); run=c.run_fit
    elif kind=="sizes": c.select_sizes_model(sid); c.set_size_grid(sid, 10,500,40); run=c.run_sizes_fit
    elif kind=="simple": c.select_simple_model(sid,"Guinier"); c.set_fit_q_range(sid,0.002,0.03); run=c.run_simple_fit
    elif kind=="modeling": c.select_modeling_model(sid); c.add_population(sid); run=c.run_modeling_fit
    elif kind=="waxs": c.select_waxs_model(sid); c.add_waxs_peak(sid,0.1); run=c.run_waxs_fit
    elif kind=="carbon": c.select_carbon_model(sid); run=c.run_carbon_fit
    elif kind=="none": run=None
    if fit and run:
        try: run(sid)
        except Exception as ex: print("FIT RAISED", kind, repr(ex)[:200])
    return sid
def vals(name, spec):
    t = spec.get("type"); 
    if isinstance(t, list): t = [x for x in t if x!="null"][0]
    if "enum" in spec: return list(spec["enum"])[:3]+["bogus"]
    if t=="integer": return [0,-1,1,99]
    if t=="number": return [0.0,-1.0,float("nan"),1e30, 0.01]
    if t=="boolean": return [True, False]
    if t=="string": return ["bogus",""]
    if t=="array": return [[],["bogus"]]
    if t=="object": return [{}, {"x":1}]
    return [None]
problems = collections.OrderedDict()
skip_cat = {"data","calculators"}
kinds = ["none","unified","sizes","simple","modeling","waxs","carbon"]
import warnings; warnings.simplefilter("ignore")
count=0
for kind in kinds:
  for fit in (False, True):
    if kind=="none" and fit: continue
    for name, ent in d._REGISTRY.items():
        if ent["category"] in skip_cat or name in ("analyze",) or name.startswith("save_") or name.endswith("_image"): continue
        if name.startswith("run_") : continue
        props = ent["schema"]["input_schema"].get("properties",{})
        req = ent["schema"]["input_schema"].get("required",[])
        others = [p for p in props if p!="session_id"]
        # one-at-a-time variation: base = first value of each required arg
        base = {p: vals(p, props[p])[0] for p in req if p!="session_id"}
        combos=[dict(base)]
        for p in others:
            for v in vals(p, props[p]):
                a=dict(base); a[p]=v; combos.append(a)
        for a in combos:
            sid = newsess(kind, fit) if count%40==0 else sid
            count+=1
            if "session_id" in props: a = dict(a, session_id=sid)
            if c.get_session_summary(sid).get("error"): sid=newsess(kind,fit); a["session_id"]=sid if "session_id" in props else None
            try:
                r = d.call_tool(name, a)
                if not is_strict_json(r):
                    key=(name,"NONSTRICT"); problems.setdefault(key, (kind,fit,{k:v for k,v in a.items() if k!="session_id"}))
                elif isinstance(r,dict) and r.get("code")=="BAD_ARGUMENTS" and "unexpected keyword" not in r["error"] and "missing" not in r["error"]:
                    key=(name,"TYPEERR:"+r["error"][:90]); problems.setdefault(key,(kind,fit,{k:v for k,v in a.items() if k!="session_id"}))
            except Exception as ex:
                key=(name, type(ex).__name__+":"+str(ex)[:90]); problems.setdefault(key,(kind,fit,{k:v for k,v in a.items() if k!="session_id"}))
                sid = newsess(kind, fit)
print("calls", count)
for k,v in problems.items(): print(k, "<=", v)
