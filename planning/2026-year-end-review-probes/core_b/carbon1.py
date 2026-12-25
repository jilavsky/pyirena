import numpy as np
from pyirena.core.carbon_fit import CarbonFitModel
m=CarbonFitModel()
q=np.geomspace(1e-3,6,600)
Itrue=m.evaluate(q)
rng=np.random.default_rng(0)
err=0.01*Itrue
I=Itrue+rng.normal(0,err)
print('weighting default:',m.weighting,' n_mc_runs:',m.n_mc_runs, 'n fitted', len(m.fitted_refs()))
out={}
for wt in ['sigma','relative']:
    for nmc in [0,20]:
        mm=CarbonFitModel(); mm.weighting=wt; mm.n_mc_runs=nmc
        r=mm.fit(q,I,err)
        out[(wt,nmc)]=r
        keys=list(r.errors)[:4]
        print(wt,'MC' if nmc else 'cov','success',r.success,'rchi2 %.3g'%r.reduced_chi_squared,{k:'%.3g (%.2g%%)'%(r.errors[k],100*r.errors[k]/abs(r.params[k]) if r.params.get(k) else float('nan')) for k in keys})
