import inspect, re
from pyirena.api import dispatch as d
from pyirena.api import control as ctrl
from pyirena.api.control.schemas import TOOL_SCHEMA_BY_NAME
allreg = dict(d._REGISTRY)
for n in d.SESSION_LIFECYCLE_NAMES:
    allreg[n] = {"schema": TOOL_SCHEMA_BY_NAME.get(n), "module": ctrl, "touches_files": None, "category": "life"}
for name, e in sorted(allreg.items()):
    if e["schema"] is None: print("NO SCHEMA", name); continue
    fn = getattr(e["module"], name, None)
    if fn is None: print("NO FUNC", name); continue
    sig = inspect.signature(fn)
    props = (e["schema"].get("input_schema") or {}).get("properties") or {}
    req = set((e["schema"].get("input_schema") or {}).get("required") or [])
    params = {k: v for k, v in sig.parameters.items() if v.kind not in (v.VAR_KEYWORD, v.VAR_POSITIONAL)}
    haskw = any(v.kind == v.VAR_KEYWORD for v in sig.parameters.values())
    extra = set(props) - set(params)
    missing = set(params) - set(props)
    sigreq = {k for k, v in params.items() if v.default is v.empty}
    if extra and not haskw: print("SCHEMA-ONLY", name, extra)
    if missing: print("SIG-ONLY", name, missing)
    if sigreq != req: print("REQUIRED DIFF", name, "sig:", sigreq - req, "schema:", req - sigreq)
    # defaults
    for k, p in props.items():
        if k in params and "default" in p and params[k].default is not inspect._empty and p["default"] != params[k].default:
            print("DEFAULT DIFF", name, k, p["default"], params[k].default)
    # path args in non-file tools
    for k in props:
        if re.search(r"path|file|folder|dir", k) and e["touches_files"] is False:
            print("PATHARG in non-file tool", name, k)
# functions exported by control but without schema
pub = [n for n in getattr(ctrl, "__all__", dir(ctrl)) if callable(getattr(ctrl, n, None)) and not n.startswith("_")]
print("exported no schema:", [n for n in pub if n not in TOOL_SCHEMA_BY_NAME])
print(len(allreg))
