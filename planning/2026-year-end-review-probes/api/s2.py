from common import *
import h5py, inspect
from pyirena import batch
from pyirena.io import _nxcansas_common as nc
from pyirena.io.hdf5 import readGenericNXcanSAS
print(inspect.signature(nc.append_dql))
q = np.geomspace(0.002, 0.1, 120); Rg=40.
I0 = 50*np.exp(-(q*Rg)**2/3); e=0.02*I0+1e-6
f = mk("smr.h5", q, I0, e)
with h5py.File(f, "r+") as h:
    name = h["entry"].attrs.get("default"); print("default", name, list(h["entry"].keys()))
    h.copy(f"entry/{name}", f"entry/{name}_SMR")
    g = h[f"entry/{name}_SMR/sasdata"] if "sasdata" in h[f"entry/{name}_SMR"] else h[f"entry/{name}_SMR"]
    print(list(g.keys()))
    g["I"][...] = I0*3.0
    g.create_dataset("dQl", data=0.02); g["Q"].attrs["resolutions"]="dQl"
d0 = readGenericNXcanSAS(str(W), "smr.h5"); d1 = readGenericNXcanSAS(str(W), "smr.h5", prefer_slit_smeared=True)
print("desm I0", d0["Intensity"][0], d0.get("is_slit_smeared"), " smr I0", d1["Intensity"][0], d1.get("is_slit_smeared"), d1.get("slit_length"))
for tool, sec in [("simple_fits", {"model":"Guinier","load_slit_smeared":True}),
                  ("unified_fit", {"num_levels":1,"levels":[{"G":100,"Rg":40,"B":1e-5,"P":4,"fit_G":True,"fit_Rg":True}],"load_slit_smeared":True})]:
    json.dump({"_pyirena_config": {"version":"1.3.1"}, tool: sec}, open(W/"smr_cfg.json","w"))
    if tool=="simple_fits":
        r = batch.fit_simple_from_config(f, W/"smr_cfg.json", save_to_nexus=False); print(tool, r["params"])
    else:
        r = batch.fit_unified(f, W/"smr_cfg.json", save_to_nexus=False); print(tool, r["parameters"]["levels"][0]["G"], r["model"].use_slit_smearing, r["data"]["Intensity"][0])
