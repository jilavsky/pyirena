import numpy as np, warnings
from pyirena.core import modeling as M
import pyirena.core.distributions as D
E=M.ModelingEngine(); q=np.geomspace(1e-3,0.5,50)
for dt,dp in [('lognormal',{'min_size':0.,'mean_size':100.,'sdeviation':-0.3}),('lognormal',{'min_size':0.,'mean_size':-100.,'sdeviation':0.3}),('gauss',{'mean_size':100.,'width':-5.}),('gauss',{'mean_size':100.,'width':0.}),('schulz_zimm',{'mean_size':100.,'width':-5.})]:
    p=M.SizeDistPopulation(dist_type=dt,dist_params=dp,scale=0.01)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        try:
            rg=E.build_radius_grid(p); pdf=D.pdf(dt,rg,dp); vd,nd=E.build_distributions(p,rg)
            I=E.total_intensity(M.ModelingConfig(populations=[p]),q,use_cache=False,strict=True)[0]
            print(dt,dp,'grid %.3g..%.3g'%(rg.min(),rg.max()),'pdf finite',np.isfinite(pdf).sum(),'sum',np.nansum(pdf),'vol_dist flat?',np.allclose(vd,vd[0]),'I finite',np.isfinite(I).all(), 'I[0]=%.3g'%I[0])
        except Exception as e: print(dt,dp,'EXC',type(e).__name__,str(e)[:80])
