from common import *
from pyirena.api import calculators as k
r = k.calc_contrast_energy_scan("Fe", 7.87, "H2O", 1, 0.0, 1000, 3)
print({kk: v for kk, v in r.items() if not kk.startswith("compound")})
r = k.calc_contrast_energy_scan("Fe", 7.87, "H2O", 1, 500, 600, 3)
print({kk: v for kk, v in r.items() if not kk.startswith("compound")})
r = k.calc_compound("Fe", 7.87, energy_keV=600.0); print(r.get("anomalous"), r.get("warnings"), r.get("error"))
r = k.calc_compound("Fe", 7.87, energy_keV=0.0); print(r.get("anomalous"), r.get("warnings"), r.get("error"))
r = k.calc_compound("Fe", 7.87, energy_keV=-5); print(r.get("anomalous"), r.get("warnings"), r.get("error"))
