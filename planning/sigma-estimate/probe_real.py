"""Real data with measured Idev: drop σ, estimate, compare (σ_est / Idev).

Also prints the lag-1 correlation of adjacent pseudo-residuals: ≈ -0.67 for
white noise, closer to 0 for neighbour-correlated noise (rebinned/desmeared).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import probe  # noqa: E402

from pyirena.io.h5open import open_h5  # noqa: E402

FILES = {
    "BoehNaNO2 desm": ("testData/BoehNaNO2_10m_34_84min_0923.h5", "entry/BoehNaNO2_10m_34_84min/sasdata"),
    "BoehNaNO2 SMR": ("testData/BoehNaNO2_10m_34_84min_0923.h5", "entry/BoehNaNO2_10m_34_84min_SMR/sasdata"),
    "U9 desm": ("testData/test1.h5", "entry/U9/sasdata"),
    "U9 SMR": ("testData/test1.h5", "entry/U9_SMR/sasdata"),
    "U11 desm": ("testData/test2.h5", "entry/U11/sasdata"),
    "U11 SMR": ("testData/test2.h5", "entry/U11_SMR/sasdata"),
    "DRGTMAS6 desm": ("testData/ProperNxcanSASNexus.h5", "entry/DRGTMAS6_30min/sasdata"),
    "DRGTMAS6 SMR": ("testData/ProperNxcanSASNexus.h5", "entry/DRGTMAS6_30min_SMR/sasdata"),
    "RodSfAgg": ("testData/RodSfAgg.h5", "RodSfAgg/RodSfAgg"),
    "cs_af1410 a10": ("testData/cs_af1410.h5", "AF1410_10/AF1410_a10"),
}


def lag1(q, I):
    c = probe.asinh_scale(q, I)
    y = np.arcsinh(I / c)
    x = np.log(q)
    a = (x[2:] - x[1:-1]) / (x[2:] - x[:-2])
    b = (x[1:-1] - x[:-2]) / (x[2:] - x[:-2])
    e = a * y[:-2] + b * y[2:] - y[1:-1]
    e = e / np.sqrt(probe.local_mean(e**2))          # normalise local scale
    return np.corrcoef(e[:-1], e[1:])[0, 1]


if __name__ == "__main__":
    for title, (q, I, sig, bg) in probe.make_cases().items():
        print(f"synthetic {title:34s} lag-1 {lag1(q, I):+.2f}")
    print()
    for name, (f, g) in FILES.items():
        with open_h5(f, "r") as h:
            q, I, dI = (np.asarray(h[g][k], float) for k in ("Q", "I", "Idev"))
        ok = np.isfinite(q) & np.isfinite(I) & np.isfinite(dI) & (q > 0) & (dI > 0)
        q, I, dI = q[ok], I[ok], dI[ok]
        o = np.argsort(q)
        q, I, dI = q[o], I[o], dI[o]
        print(f"== {name}  n={q.size}  Idev/I median {np.median(dI/np.abs(I)):.3%}  lag-1 {lag1(q, I):+.2f}")
        for tag, fn in (("A", probe.est_diff), ("Ap", probe.est_diff_param), ("B", probe.est_whittaker)):
            print(probe.summarise(tag, fn(q, I), dI))
