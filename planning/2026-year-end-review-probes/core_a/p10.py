import numpy as np, warnings, logging
warnings.simplefilter('ignore'); logging.disable(logging.CRITICAL)
from pyirena.core.sizes import SizesDistribution
def ff(q,r):
    x=np.outer(q,r); return (3*(np.sin(x)-x*np.cos(x))/x**3)**2
rf=np.geomspace(5,3000,6000); mu,sg=np.log(200.),0.25; vf_true=0.02
pv=vf_true*np.exp(-(np.log(rf)-mu)**2/(2*sg*sg))/(rf*sg*np.sqrt(2*np.pi))
q=np.geomspace(1e-3,0.3,250); V=4/3*np.pi*rf**3
I=np.trapezoid(ff(q,rf)*V*pv, rf, axis=1)*100*1e-4
rng=np.random.default_rng(1); err=0.02*I; Iobs=I+err*rng.standard_normal(len(q))
s=SizesDistribution(); s.r_min,s.r_max,s.n_bins=20,1500,100; s.contrast=100; s.method='maxent'; s.maxent_sky_background=1e-2
for k in range(3):
    r=s.fit(q,Iobs,err); print('maxent pass',k,'sky now %.3e vf=%.6f chi2=%.2f iters=%d note=%s'%(s.maxent_sky_background,r['volume_fraction'],r['chi_squared'],r['n_iterations'],r['sky_note']))
for method,kw in (('tnnls',{}),('maxent',{'maxent_max_iter':5}),('montecarlo',{'montecarlo_max_iter':200})):
    s=SizesDistribution(); s.r_min,s.r_max,s.n_bins=20,1500,40; s.contrast=100; s.method=method
    for a,b in kw.items(): setattr(s,a,b)
    r=s.fit(q,Iobs,err,rng=1); print(method,kw,'success',r['success'],'|',r['message'],'| chi2/M=%.1f'%(r['chi_squared']/len(q)))
