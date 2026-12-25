import numpy as np, warnings, logging
warnings.simplefilter('ignore')
from pyirena.core.sizes import SizesDistribution, number_distribution, surface_distribution
# independent forward model: lognormal volume distribution of spheres
def ff(q,r):
    x=np.outer(q,r); F=3*(np.sin(x)-x*np.cos(x))/x**3
    return F**2
rf=np.geomspace(5,3000,6000)
mu,sg=np.log(200.),0.25; vf_true=0.02
pv=vf_true*np.exp(-(np.log(rf)-mu)**2/(2*sg*sg))/(rf*sg*np.sqrt(2*np.pi))   # dV/dr, integral = vf
contrast=100.  # 1e20 cm^-4
q=np.geomspace(1e-3,0.3,250)
V=4/3*np.pi*rf**3
I=np.trapezoid(ff(q,rf)*V*pv, rf, axis=1)*contrast*1e-4 
bg=0.0
rng=np.random.default_rng(1)
err=0.02*I
Iobs=I+err*rng.standard_normal(len(q))
rg_true_rms=np.sqrt(np.trapezoid(rf**2*pv,rf)/vf_true)
rg_guinier=np.sqrt(0.6*np.trapezoid(rf**5*pv,rf)/np.trapezoid(rf**3*pv,rf))
print('true vf',vf_true,'rms r',rg_true_rms,'true Guinier Rg',rg_guinier,'mean r(vol)',np.trapezoid(rf*pv,rf)/vf_true)
for method in ('regularization','maxent','tnnls','montecarlo'):
  for nb,logsp in ((100,True),(40,True),(100,False)):
    s=SizesDistribution(); s.r_min,s.r_max,s.n_bins=20,1500,nb; s.log_spacing=logsp; s.contrast=contrast; s.method=method
    s.montecarlo_n_repetitions=3; s.montecarlo_max_iter=20000
    r=s.fit(q,Iobs,err,rng=3)
    d,rg_=r['distribution'],r['r_grid']
    print(f"{method:14s} nb={nb} log={logsp} vf={r['volume_fraction']:.5f} rg={r['rg']:.1f} peak={rg_[np.argmax(d)]:.0f} chi2/M={r['chi_squared']/len(q):.2f} mean_r={np.trapezoid(rg_*d,rg_)/np.trapezoid(d,rg_):.1f}")
print('--- bin-averaged G (independent construction) ---')
from pyirena.core.form_factors import build_g_matrix, make_r_grid
def g_avg(q,rg,contrast,nsub=15):
    e=np.empty(len(rg)+1); e[1:-1]=0.5*(rg[1:]+rg[:-1]); e[0]=rg[0]; e[-1]=rg[-1]
    G=np.zeros((len(q),len(rg)))
    for j in range(len(rg)):
        rr=np.linspace(e[j],e[j+1],nsub)
        G[:,j]=build_g_matrix(q,rr,'sphere',contrast).mean(axis=1)
    return G
for nb,logsp in ((40,True),(100,False),(100,True)):
    s=SizesDistribution(); s.r_min,s.r_max,s.n_bins=20,1500,nb; s.log_spacing=logsp; s.contrast=contrast; s.method='maxent'
    s._build_g_matrix=lambda q,rg: g_avg(q,rg,contrast)
    r=s.fit(q,Iobs,err)
    print(f"maxent avgG nb={nb} log={logsp} vf={r['volume_fraction']:.5f} rg={r['rg']:.1f} chi2/M={r['chi_squared']/len(q):.2f}")
