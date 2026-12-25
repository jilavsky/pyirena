from common import *
logging.disable(logging.CRITICAL)
import inspect, h5py, shutil
from pyirena import api as papi
from pyirena.api._json import is_strict_json
T = W/"readtest"; shutil.rmtree(T, ignore_errors=True); T.mkdir()
for n in ["u1b.h5","rt_sizes.h5","rt_simple.h5","rt_mod.h5","u3.h5","smr.h5"]:
    if (W/n).exists(): shutil.copy(W/n, T/n)
(T/"garbage.h5").write_bytes(b"not an hdf5 file at all")
with h5py.File(T/"empty.h5","w") as h: h.create_group("entry")
with h5py.File(T/"emptygroups.h5","w") as h:
    e = h.create_group("entry")
    for g in ["unified_fit_results","sizes_results","simple_fit_results","modeling_results","waxs_peakfit_results","carbon_fit_results","saxs_morph_results","fractals_results"]: e.create_group(g)
q = np.geomspace(0.001,0.2,50); I = np.full(50, np.nan); I[:5]=1
from pyirena.io.nxcansas_unified import create_nxcansas_file
create_nxcansas_file(T/"nan.h5", q, I, None, sample_name="nan")
readers = [n for n in dir(papi) if n.startswith(("read_","inspect_"))]
print(readers)
probs = {}
for f in sorted(T.iterdir()):
    for n in readers:
        fn = getattr(papi, n); kw = {}
        if "include_arrays" in inspect.signature(fn).parameters: kw["include_arrays"] = True
        try:
            r = fn(str(f), **kw)
            if not is_strict_json(r): probs[(n, f.name)] = "NONSTRICT"
            elif isinstance(r, dict) and r.get("error"): probs.setdefault((n, "ERR:"+str(r.get("code"))), f.name)
        except Exception as ex: probs[(n, f.name)] = f"RAISED {type(ex).__name__}: {str(ex)[:90]}"
for k, v in probs.items(): print(k, v)
for fn, a in ((papi.list_files, (str(T),)), (papi.summarize_folder, (str(T),))):
    try: r = fn(*a); print(fn.__name__, is_strict_json(r), json.dumps(r, default=str)[:300])
    except Exception as ex: print(fn.__name__, "RAISED", type(ex).__name__, str(ex)[:150])
for tool, par in (("unified_fit","Rg"),("unified_fit","levels[0].Rg"),("simple_fits","R"),("sizes","rg"),("modeling","background")):
    try: r = papi.tabulate_parameter(str(T), tool, par); print("tabulate", tool, par, is_strict_json(r), json.dumps(r, default=str)[:350])
    except Exception as ex: print("tabulate", tool, par, "RAISED", type(ex).__name__, str(ex)[:150])
