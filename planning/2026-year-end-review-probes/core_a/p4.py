import numpy as np, warnings
warnings.simplefilter('ignore')
from pyirena.core.fit_metrics import fit_quality_metrics
from pyirena.core.unified import UnifiedFitModel
from pyirena.core.sizes import SizesDistribution
from pyirena.core.fit_runner import run_unified, run_sizes
# --- P2 fit_metrics floor
q=np.geomspace(1e-4,0.3,300)
I=1e-7*q**-4+0.01
M=I.copy(); hi=q>0.05; M[hi]*=10        # model 10x too high over the top of the q range
m=fit_quality_metrics(q,I,M,0.02*I,4)
print('P2 max_abs_frac_misfit',m['max_abs_frac_misfit'],'q_at',m['q_at_max_frac_misfit'],
      'n NaN frac',int(np.isnan(m['frac_residual']).sum()),'of',len(q),
      'lowest q excluded', m['q_valid'][np.isnan(m['frac_residual'])].min())
print('   bands', [(round(b['q_lo'],4),b['max_abs_frac_misfit']) for b in m['bands']])
# --- P4 calculate_invariant mutating RgCO
u=UnifiedFitModel(2); u.levels[0].Rg=20; u.levels[1].Rg=500; u.levels[1].link_RGCO=True
u.calculate_intensity(q); print('P4 RgCO before',u.levels[1].RgCO)
r=u.calculate_invariant(1); print('   RgCO after calculate_invariant',u.levels[1].RgCO, r['invariant'])
# --- P8 x0 outside limits
u=UnifiedFitModel(1); l=u.levels[0]; l.Rg=50;l.G=100;l.B=1e-4
Iu=u.calculate_intensity(q)+0.0
l.B=1e-3; l.B_limits=(1e-6,5e-4)
try:
    r=run_unified(u,q,Iu,0.02*Iu); print('P8 ok',r.success)
except Exception as e: print('P8 raises',type(e).__name__,e)
# --- P9 nothing to fit
u=UnifiedFitModel(1); l=u.levels[0]; l.fit_Rg=l.fit_G=l.fit_B=False; u.fit_background=False
try:
    r=run_unified(u,q,Iu,0.02*Iu); print('P9 ok',r.success, r.result['reduced_chi_squared'])
except Exception as e: print('P9 raises',type(e).__name__,e)
# --- P7 duplicate q with smearing
u=UnifiedFitModel(1); u.use_slit_smearing=True; u.slit_length=0.02
q2=np.sort(np.concatenate([q,q[100:103]])); I2=np.interp(q2,q,Iu)
for nm,(qq,II) in {'dup':(q2,I2),'desc':(q[::-1],Iu[::-1])}.items():
    try:
        r=run_unified(u,qq,II,0.02*II); print('P7',nm,'ok',r.success)
    except Exception as e: print('P7',nm,'raises',type(e).__name__,e)
s=SizesDistribution(); s.use_slit_smearing=True; s.slit_length=0.02
pass
s=SizesDistribution()
r=run_sizes(s,q[::-1],Iu[::-1],0.02*Iu[::-1]); print('P7 sizes desc nosmear', r.success, r.result['message'][:60])
# --- P6 fit_power_law smeared identity
s=SizesDistribution(); s.use_slit_smearing=True; s.slit_length=0.02
from pyirena.core.smearing import SlitSmearer
qq=np.geomspace(1e-3,0.3,200)
Ism=SlitSmearer(qq,0.02).smear_model(lambda x:2e-6*x**-3.5)
s.power_law_B=1e-6; s.power_law_P=3.0
print('P6',s.fit_power_law(qq,Ism,1e-3,0.02))
