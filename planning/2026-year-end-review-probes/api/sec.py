import os
os.environ["PYIRENA_DATA_ROOT"] = "/tmp/pyirena_review/api/work/root"
from common import *
logging.disable(logging.CRITICAL)
import shutil, inspect
root = W/"root"; shutil.rmtree(root, ignore_errors=True); root.mkdir()
outside = W/"outside"; shutil.rmtree(outside, ignore_errors=True); outside.mkdir()
q = np.geomspace(0.001, 0.2, 100); I = 10*np.exp(-(40*q)**2/3)+0.1; e=0.05*I
from pyirena.io.nxcansas_unified import create_nxcansas_file
create_nxcansas_file(root/"in.h5", q, I, e, sample_name="in"); create_nxcansas_file(outside/"secret.h5", q, 5*I, e, sample_name="secret")
np.savetxt(outside/"secret.dat", np.c_[q, I, e]); np.savetxt(root/"in.dat", np.c_[q, I, e])
os.symlink(outside/"secret.h5", root/"link.h5")
from pyirena import api as papi
from pyirena.api import control as c, data_ops as o
def t(label, fn, *a, **k):
    try: r = fn(*a, **k)
    except Exception as ex: print(label, "RAISED", type(ex).__name__, str(ex)[:100]); return
    if isinstance(r, dict): print(label, "->", r.get("code") or ("OK " + str(list(r.keys())[:5])), (r.get("error") or "")[:80])
    else: print(label, "->", type(r))
sec = str(outside/"secret.h5")
for name in ["inspect_file","read_reduced_data","read_metadata","read_unified_fit","read_simple_fit","read_size_distribution","read_modeling","read_waxs_peakfit","read_fractals","read_merge_provenance","read_manipulation_provenance","read_carbon_fit","read_saxs_morph"]:
    if hasattr(papi, name): t(name, getattr(papi, name), sec)
t("list_files", papi.list_files, str(outside)); t("summarize_folder", papi.summarize_folder, str(outside))
t("read via symlink", papi.read_reduced_data, str(root/"link.h5"))
t("read via ..", papi.read_reduced_data, str(root/".."/"outside"/"secret.h5"))
t("plot_iq out outside", papi.plot_iq, paths=[str(root/"in.h5")], output_path=str(outside/"p.png"))
t("plot_iq in outside", papi.plot_iq, paths=[sec])
t("tabulate", papi.tabulate_parameter, str(outside), "unified_fit", "Rg") if hasattr(papi,"tabulate_parameter") else None
t("open_dataset", c.open_dataset, sec)
sid = c.open_dataset(str(root/"in.h5"))["session_id"]; c.select_model(sid); c.run_fit(sid)
t("save_fit outside", c.save_fit, sid, str(outside/"saved.h5"))
t("save_fit inside", c.save_fit, sid, str(root/"saved.h5"))
t("export_fit_report", c.export_fit_report, sid)
r = c.get_fit_image(sid); print("image_path:", r.get("image_path"))
t("scale outside in", o.scale_data, sec)
t("scale out outside", o.scale_data, str(root/"in.h5"), output_folder=str(outside))
t("scale default out (root_manip is OUTSIDE root)", o.scale_data, str(root/"in.h5"))
t("scale text inside", o.scale_data, str(root/"in.dat"))
t("match_merge", o.match_merge_files, str(outside), str(outside))
print(sorted(p.name for p in outside.iterdir()), sorted(p.name for p in root.iterdir()))
