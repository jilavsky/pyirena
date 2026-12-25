import numpy as np, xraydb, logging
logging.basicConfig(level=logging.WARNING)
from pyirena.core import scattering_contrast as sc
print("f1 Fe 10keV", xraydb.f1_chantler('Fe',10000), "f1 Fe 7.112keV", xraydb.f1_chantler('Fe',7112))
w=sc.compute_compound('H2O',1.0); print('H2O', w.xray_sld, w.neutron_sld, w.mol_weight)
a=sc.compute_anomalous(w,12.0); print('H2O anom', a)
for f in ['D2O','H[2]2O','Ca3(PO4)2','Fe2.5O4','(SiO2)0.5(Al2O3)0.5','CuSO4(H2O)5','CuSO4 5H2O', 'T2O','h2o','SiO2@2.2']:
    try:
        c=sc.compute_compound(f,1.1); an=sc.compute_anomalous(c,12.0)
        print(f, c._element_counts, 'xsld',round(c.xray_sld,4),'anom',round(an.xray_sld_anom,4),'nsld',round(c.neutron_sld,4),'M',round(c.mol_weight,3), 'mu',round(an.mu_linear,4))
    except Exception as e: print(f,'ERR',type(e).__name__,e)
# D via override
c=sc.compute_compound('H2O',1.1,isotope_overrides={'H':'2'}); print('H2O ovr', c.xray_sld, c.neutron_sld, c.mol_weight)
for f,m in [('Au0.35Ag0.65','weight_fraction_elements'),('Y2O3:0.10 ZrO2:0.90','weight_fraction_compounds'),('Y2O3:10% ZrO2:90%','weight_fraction_compounds'),('Y2O3:10 ZrO2:90','weight_fraction_compounds'),('Y2O3:1 ZrO2:99','weight_fraction_compounds'),('Y2O3:1% ZrO2:99%','weight_fraction_compounds'),('Y2O3:0.5% ZrO2:99.5%','weight_fraction_compounds'), ('Y2O3:0.5 ZrO2:99.5','weight_fraction_compounds')]:
    try:
        c=sc.compute_compound(f,6.0,mode=m); print(f, c._element_counts, c.xray_sld, c.neutron_sld)
    except Exception as e: print(f,'ERR',e)
