import numpy as np, warnings, logging
warnings.simplefilter('ignore'); logging.disable(logging.CRITICAL)
from pyirena.core.sizes import SizesDistribution
from pyirena.core.fit_runner import run_sizes
def ff(q,r):
    x=np.outer(q,r); return (3*(np.sin(x)-x*np.cos(x))/x**3)**2
rf=np.geomspace(5,3000,6000); mu,sg=np.log(200.),0.25; vf_true=0.02
pv=vf_true*np.exp(-(np.log(rf)-mu)**2/(2*sg*sg))/(rf*sg*np.sqrt(2*np.pi))
q=np.geomspace(1e-3,0.3,250); V=4/3*np.pi*rf**3
I=np.trapezoid(ff(q,rf)*V*pv, rf, axis=1)*100*1e-4
bg=0.5
rng=np.random.default_rng(1)
Iobs=(I+bg)*(1+0.02*rng.standard_normal(len(q)))
print('points where signal < 2% of background:',int(np.sum(I<0.02*bg)),'of',len(q))
def run(tag,err,**kw):
    s=SizesDistribution(); s.r_min,s.r_max,s.n_bins=20,1500,150; s.contrast=100; s.method='maxent'; s.background=bg
    for k,v in kw.items(): setattr(s,k,v)
    r=run_sizes(s,q,Iobs,err).result
    d,rg=r['distribution'],r['r_grid']
    small=np.trapezoid(np.where(rg<60,d,0),rg)
    e=r['err']; sub=r['I_data']-bg
    print(f"{tag:28s} vf={r['volume_fraction']:.5f} (true 0.02) vf(r<60A)={small:.5f} rg={r['rg']:.1f} chi2/M={r['chi_squared']/r['n_data']:.3g}  min err/I_obs={np.min(e/r['I_data']):.2e}")
run('measured 2% errors',0.02*Iobs)
run('no errors (invented 5%)',None)
run('fractional_error 5%',None,fractional_error=True,fractional_error_value=0.05)
