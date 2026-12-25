from common import *
logging.disable(logging.CRITICAL)
from pyirena.api import calculators as k
for lo, hi in [(0.001,10),(0.005,10),(0.01,10),(0.02,10),(0.1,10),(1,20),(5,450),(5,500),(5,1000)]:
    r = k.calc_contrast_energy_scan("Fe", 7.87, "H2O", 1, lo, hi, 4)
    print(lo, hi, "mu_1:", [round(x,3) for x in r["mu_1"]], "T:", [round(x,3) for x in r["transmission_sample"]], [kk for kk in r if "warn" in kk or "note" in kk])
