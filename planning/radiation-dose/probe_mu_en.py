"""Probe for the radiation-dose plan (26-12-2026).

1. How much of the total attenuation is real absorption, per material/energy.
2. Which tabulated combination reproduces NIST mu_en/rho for water.

Run with the pyirena env:  python planning/radiation-dose/probe_mu_en.py
"""
import numpy as np
import xraydb

# NIST XCOM/Hubbell-Seltzer mu_en/rho for liquid water [cm^2/g]
# https://physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/water.html
NIST_WATER_MU_EN = {8: 9.915, 10: 4.944, 15: 1.374, 20: 0.5503,
                    30: 0.1557, 40: 0.06947, 50: 0.04223, 80: 0.02597}


def kn_energy_transfer_fraction(E_keV: float) -> float:
    """Mean fraction of photon energy given to the Compton electron (Klein–Nishina)."""
    k = E_keV / 510.99895
    th = np.linspace(0.0, np.pi, 20001)
    c = np.cos(th)
    P = 1.0 / (1.0 + k * (1.0 - c))                      # E'/E
    dsig = 0.5 * P**2 * (P + 1.0 / P - np.sin(th)**2) * np.sin(th)
    return float(np.trapezoid(dsig * (1.0 - P), th) / np.trapezoid(dsig, th))


def absorbed_vs_attenuated() -> None:
    mats = {"water": "H2O", "protein": "C5H8N1O2", "polyethylene": "CH2",
            "PMMA": "C5H8O2", "carbon": "C", "SiO2": "SiO2", "Al2O3": "Al2O3",
            "TiO2": "TiO2", "Fe2O3": "Fe2O3", "PbS": "PbS"}
    for E in (12, 21):
        w = xraydb.material_mu("H2O", E * 1e3, density=1.0, kind="photo")
        print(f"\nE = {E} keV   mu_ph/rho  mu_tot/rho  f=ph/tot  (mu_ph/rho)/water")
        for name, f in mats.items():
            p = xraydb.material_mu(f, E * 1e3, density=1.0, kind="photo")
            t = xraydb.material_mu(f, E * 1e3, density=1.0)
            print(f"  {name:14s} {p:9.3f} {t:9.3f} {p / t:8.2f} {p / w:9.2f}")


def mu_en_vs_nist() -> None:
    print("\nwater: Elam photo + Elam incoh x KN fraction vs NIST mu_en/rho")
    for E, nist in NIST_WATER_MU_EN.items():
        e = E * 1e3
        ph = xraydb.material_mu("H2O", e, density=1.0, kind="photo")
        inc = xraydb.material_mu("H2O", e, density=1.0, kind="incoh")
        est = ph + inc * kn_energy_transfer_fraction(E)
        print(f"  {E:3d} keV  NIST {nist:8.4f}  est {est:8.4f}  ratio {est / nist:6.3f}")


if __name__ == "__main__":
    absorbed_vs_attenuated()
    mu_en_vs_nist()
