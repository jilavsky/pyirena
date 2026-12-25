import numpy as np, warnings, copy
warnings.simplefilter('ignore')
from pyirena.core.unified import UnifiedFitModel
from pyirena.core.fit_runner import run_unified
from pyirena.core import mc_uncertainty as mcu
q=np.geomspace(1e-3,0.5,200)
def base():
    u=UnifiedFitModel(1); l=u.levels[0]; l.Rg=50;l.G=100;l.B=1e-5;l.P=4; u.background=0.002
    return u
t=base(); Itrue=t.calculate_intensity(q)
sig=np.maximum(0.03*Itrue,0.01)       # noise floor 0.01 >> background 0.002 at high q: I<0 common
rng=np.random.default_rng(0)
# (a) truth: scatter of fitted background over independent noisy datasets
bgs=[]
for k in range(60):
    u=base(); r=run_unified(u,q,Itrue+sig*rng.standard_normal(len(q)),sig); bgs.append(u.background)
print('true sampling std of background: %.5f  mean %.5f'%(np.std(bgs,ddof=1),np.mean(bgs)))
# (b) pyirena MC on one dataset
I1=Itrue+sig*np.random.default_rng(5).standard_normal(len(q))
print('fraction of points I<=0:',np.mean(I1<=0))
u=base(); run=run_unified(u,q,I1,sig,n_mc_runs=60,seed=1)
print('fit bg %.5f  MC sigma(bg) %.5f'%(u.background,run.mc['uncertainties']['background']))
# (c) same MC without the positive floor
orig=mcu.perturbed_intensities
mcu.perturbed_intensities=lambda I,s,n,seed=None,floor=None: orig(I,s,n,seed,None)
u=base(); run=run_unified(u,q,I1,sig,n_mc_runs=60,seed=1)
print('no-floor MC sigma(bg) %.5f'%run.mc['uncertainties']['background'])
# mean of MC refit backgrounds with floor vs fit
