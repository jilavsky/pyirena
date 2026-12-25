import numpy as np, copy
from scipy.integrate import quad
from pyirena.core.unified import UnifiedFitModel
from pyirena.core.fit_runner import run_unified
def make(truth_bg=0.05):
    m=UnifiedFitModel(num_levels=2)
    l1,l2=m.levels
    # level 1: small particles Rg=50
    l1.Rg=50;l1.G=100;l1.P=4;l1.B=100*1.62*16/50**4*0+ 4e-5 ;l1.fit_P=False
    # level 2: large-scale power law (Rg huge) -> low-q Porod slope
    l2.Rg=1e6;l2.G=1e-10;l2.P=4;l2.B=2e-7;l2.RgCO=50;l2.fit_P=True;l2.fit_G=False;l2.fit_Rg=False
    m.background=truth_bg
    return m
SL=0.03
q=np.geomspace(1e-4,0.3,160)
m=make()
ideal=lambda x: m.calculate_intensity(np.atleast_1d(x))[0]
def exact(qq):
    pts=[p for p in (qq,3*qq,10*qq,30*qq,100*qq) if p<SL]
    return quad(lambda l: ideal(np.sqrt(qq*qq+l*l)),0,SL,points=pts or None,limit=400,epsrel=1e-10)[0]/SL
I=np.array([exact(x) for x in q])
m.use_slit_smearing=True; m.slit_length=SL
py=m.calculate_intensity_smeared(q)
print('model/exact-1 at lowest q:',np.round(py[:12]/I[:12]-1,4))
print('max dev elsewhere', np.abs(py[20:]/I[20:]-1).max())
err=0.02*I
for l in m.levels: l.Rg_limits=(l.Rg*0.2,l.Rg*5); l.G_limits=(l.G*0.2,l.G*5); l.B_limits=(l.B*0.2,l.B*5); l.P_limits=(2,5)
truth=copy.deepcopy(m)
run=run_unified(m,q,I,err)
for i,(a,b) in enumerate(zip(truth.levels,m.levels)):
    print('L',i+1,{k:(getattr(a,k),round(getattr(b,k)/getattr(a,k),4)) for k in ('Rg','G','P','B')})
print('bg',m.background/truth.background,'chi2r',run.result['reduced_chi_squared'])
