from common import *
logging.disable(logging.CRITICAL)
from pyirena.api import data_ops as o
from pyirena.api._json import is_strict_json
from pyirena.io.hdf5 import readGenericNXcanSAS
import shutil
D = W/"dops"; shutil.rmtree(D, ignore_errors=True); shutil.rmtree(str(D)+"_manip", ignore_errors=True); shutil.rmtree(str(D)+"_merged", ignore_errors=True); D.mkdir()
def mkd(name, q, I, e=None):
    from pyirena.io.nxcansas_unified import create_nxcansas_file
    p = D/name; create_nxcansas_file(p, q, I, e, sample_name=Path(name).stem); return str(p)
def rd(p):
    p=Path(p); d = readGenericNXcanSAS(str(p.parent), p.name); return d["Q"], d["Intensity"], d.get("Error")
def call(label, fn, *a, **k):
    global _once
    try:
        r = fn(*a, **k)
    except Exception as ex:
        print(label, "RAISED", type(ex).__name__, str(ex)[:150]); return None
    s = {kk: vv for kk, vv in r.items() if kk in ("error","code","output_file","n_points","n_dropped_nonpositive","scale","warnings","n_points_out","n_points_in")}
    print(label, "| strict:", is_strict_json(r), "|", json.dumps(s, default=str)[:400]); return r
q = np.geomspace(0.001, 0.2, 100); I = 10*np.exp(-(40*q)**2/3)+0.1; e = 0.05*I
a = mkd("a.h5", q, I, e); b = mkd("b.h5", q, 0.5*I, 0.05*0.5*I)
r = call("scale x2 bg 0.05", o.scale_data, a, scale_I=2.0, background=0.05)
if r and r.get("output_path"): Q,J,E = rd(r["output_path"]); print("   I[0]", J[0], "exp", 2*I[0]-0.05, "E[0]", E[0], "exp", 2*e[0])
r = call("scale 0", o.scale_data, a, scale_I=0.0)
r = call("scale -1", o.scale_data, a, scale_I=-1.0)
r = call("scale nan", o.scale_data, a, scale_I=float("nan"))
r = call("trim", o.trim_data, a, q_min=0.01, q_max=0.1)
if r and r.get("output_path"): Q,J,E = rd(r["output_path"]); print("   q range", Q.min(), Q.max(), len(Q), "expected n", int(np.sum((q>=0.01)&(q<=0.1))))
r = call("trim reversed", o.trim_data, a, q_min=0.1, q_max=0.01)
r = call("trim none left", o.trim_data, a, q_min=0.5)
r = call("rebin log 20", o.rebin_data, a, n_points=20)
if r and r.get("output_path"): Q,J,E = rd(r["output_path"]); print("   n", len(Q), Q[0], Q[-1], J[0], J[-1], "E/I", (E/J)[:3])
r = call("rebin n=1", o.rebin_data, a, n_points=1)
r = call("rebin n=0", o.rebin_data, a, n_points=0)
r = call("rebin lin up 500", o.rebin_data, a, mode="linear", n_points=500)
if r and r.get("output_path"): Q,J,E = rd(r["output_path"]); print("   n", len(Q), "E/I", (E/J)[:3], (E/J)[-3:])
r = call("subtract a-b", o.subtract_data, a, b)
if r and r.get("output_path"): Q,J,E = rd(r["output_path"]); print("   I[0]", J[0], "exp", 0.5*I[0], "E[0]", E[0], "exp", np.hypot(e[0], 0.5*e[0]))
r = call("subtract a-a", o.subtract_data, a, a)
r = call("subtract scale 3", o.subtract_data, a, b, buffer_scale=3.0)
r = call("subtract auto", o.subtract_data, a, b, auto_scale=True, auto_q_min=0.1, auto_q_max=0.2)
print("   ", {k: r.get(k) for k in r if "scale" in k} if r else None)
r = call("divide a/b", o.divide_data, a, b)
if r and r.get("output_path"): Q,J,E = rd(r["output_path"]); print("   I[0]", J[0], "exp 2", "E[0]", E[0], "exp", 2*np.hypot(0.05,0.05))
r = call("average a,b", o.average_data, [a, b])
if r and r.get("output_path"): Q,J,E = rd(r["output_path"]); print("   I[0]", J[0], "exp", 0.75*I[0], "E[0]", E[0], "prop", 0.5*np.hypot(e[0],0.5*e[0]), "sem", np.std([I[0],0.5*I[0]],ddof=1)/np.sqrt(2))
r = call("average single", o.average_data, [a])
r = call("average empty", o.average_data, [])
r = call("average a,a", o.average_data, [a, a])
# name collision: same stem in two folders -> default folder differs; with output_folder same
(D/"sub").mkdir(); a2 = str(D/"sub"/"a.h5"); from pyirena.io.nxcansas_unified import create_nxcansas_file; create_nxcansas_file(Path(a2), q, 7*I, 7*e, sample_name="a")
out = str(W/"dops_out"); shutil.rmtree(out, ignore_errors=True)
r1 = call("scale a -> out", o.scale_data, a, scale_I=1.0, output_folder=out)
r2 = call("scale sub/a -> out", o.scale_data, a2, scale_I=1.0, output_folder=out)
print("   same output file:", r1["output_path"]==r2["output_path"], r1["output_path"])
# output folder = source folder: trimmed overwritten by second op? and operating on own output
r = call("scale in place folder", o.scale_data, a, scale_I=2.0, output_folder=str(D))
# merge
q1 = np.geomspace(0.001, 0.05, 80); q2 = np.geomspace(0.02, 0.5, 80); f = lambda q: 10*np.exp(-(40*q)**2/3)+0.1
m1 = mkd("m_usaxs.h5", q1, f(q1), 0.03*f(q1)); m2 = mkd("m_saxs.h5", q2, 0.5*f(q2), 0.03*0.5*f(q2))
r = call("merge", o.merge_datasets, m1, m2)
print("   ", {k: v for k, v in (r or {}).items() if not isinstance(v, (list,))} )
