"""Item 14: compare slit-smearing l-grids on real USAXS files (DSM -> SMR)."""
import glob, sys
from pathlib import Path
import numpy as np
from pyirena.io.hdf5 import readGenericNXcanSAS
from pyirena.core import smearing as S

REPO = Path(__file__).resolve().parents[3]  # planning/2026-year-end-review-probes/main/ -> repo
FILES = sorted(glob.glob(str(REPO / "testData" / "**" / "*.h5"), recursive=True))

def nodes_uniform(SL, n=200):
    l = np.linspace(0, SL, n); w = np.full(n, l[1]-l[0]); w[0]*=.5; w[-1]*=.5
    return l, w/SL

def nodes_cubic(SL, n=200):
    u = np.linspace(0, 1, n); l = SL*u**3
    w = np.zeros(n); d = np.diff(l); w[:-1] += d/2; w[1:] += d/2
    return l, w/SL

def smear_tab(q, I, SL, nodes):
    """pyIrena smear_curve logic (log-log interp, power-law tail) with chosen l nodes."""
    l, w = nodes(SL)
    r = np.sqrt(q[:, None]**2 + l[None, :]**2)
    pos = I > 0; lq, lI = np.log(q[pos]), np.log(I[pos])
    qmax = q[-1]
    out = np.empty_like(r)
    inn = r <= qmax
    out[inn] = np.exp(np.interp(np.log(r[inn]), lq, lI))
    if np.any(~inn):
        out[~inn] = S._extrapolate(r[~inn], q, I, qmax, "power_law")
    return (out * w).sum(axis=1)

def smear_igor(q, I, SL):
    """IR1B_SmearData transcription (linear interp, ramp extension, l from data spacing)."""
    n0 = q.size; n1 = 2*n0 if n0 < 300 else n0+300
    qt = np.resize(q, n1).astype(float); It = np.resize(I, n1).astype(float)
    qt[n0:] = qt[n0-1] + 20*qt[:n1-n0]
    It[n0:] = It[n0-1]*(1-(qt[n0:]-qt[n0])/(20*qt[n0-1]))
    lq = 2*SL*(q-q[0])/(q[-1]-q[0])
    keep = lq <= SL
    l = np.append(lq[keep], SL)
    out = np.empty(n0)
    for i, qi in enumerate(q):
        y = np.interp(np.sqrt(qi**2 + l**2), qt, It)
        out[i] = np.trapezoid(y, l)/SL
    return out

rows = []
for f in FILES:
    try:
        d = readGenericNXcanSAS(*f.rsplit("/", 1))
        s = readGenericNXcanSAS(*f.rsplit("/", 1), prefer_slit_smeared=True)
    except Exception:
        continue
    if not d or not s or not s.get("slit_length"):
        continue
    SL = float(s["slit_length"]); q, I = d["Q"], d["Intensity"]
    m = np.isfinite(q) & np.isfinite(I) & (q > 0) & (I > 0)
    q, I = q[m], I[m]
    if q.size < 20:
        continue
    o = np.argsort(q); q, I = q[o], I[o]
    old = smear_tab(q, I, SL, nodes_uniform)
    new = smear_tab(q, I, SL, nodes_cubic)
    ig = smear_igor(q, I, SL)
    qs, Is = s["Q"], s["Intensity"]
    ms = np.isfinite(Is) & (Is > 0) & (qs > 0)
    meas = np.exp(np.interp(np.log(q), np.log(qs[ms]), np.log(Is[ms]), left=np.nan, right=np.nan))
    lo = slice(0, 15)
    def dev(a, b, sl=slice(None)):
        x = np.abs(a[sl]/b[sl]-1); x = x[np.isfinite(x)]
        return 100*np.median(x) if x.size else np.nan
    rows.append((f.split("/")[-1][:28], q[0], SL, SL/q[0],
                 dev(old, meas, lo), dev(new, meas, lo), dev(ig, meas, lo),
                 100*np.max(np.abs(old[lo]/ig[lo]-1)), 100*np.max(np.abs(new[lo]/ig[lo]-1)),
                 dev(old, meas), dev(new, meas), dev(ig, meas)))

print(f"{'file':28} {'Qmin':>8} {'SL':>7} {'SL/Qmin':>7} | median |dev| vs measured SMR, first 15 pts | max |pyI-Igor| first15 | median all pts")
print(f"{'':28} {'':8} {'':7} {'':7} |   old      new     Igor         |   old     new  |  old   new   Igor")
for r in rows:
    print(f"{r[0]:28} {r[1]:8.2e} {r[2]:7.4f} {r[3]:7.0f} | {r[4]:6.2f}%  {r[5]:6.2f}%  {r[6]:6.2f}%     | {r[7]:6.2f}% {r[8]:6.2f}% | {r[9]:5.2f} {r[10]:5.2f} {r[11]:5.2f}")
