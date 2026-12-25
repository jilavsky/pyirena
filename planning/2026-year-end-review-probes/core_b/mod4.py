import numpy as np, warnings
warnings.simplefilter('ignore')
from pyirena.core import modeling as M
E=M.ModelingEngine(); q=np.geomspace(1e-3,0.5,80)
good=M.SizeDistPopulation(dist_type='schulz_zimm',dist_params={'mean_size':100.,'width':20.},dist_params_fit={'mean_size':True,'width':True},dist_params_limits={'mean_size':(1,1e4),'width':(1,1e3)},scale=0.01)
cfg=M.ModelingConfig(populations=[good],background=0.01,no_limits=True)
I=E.total_intensity(cfg,q,use_cache=False)[0]; dI=0.03*I
x0,lo,hi,keys=E._pack_params(cfg)
print('keys',keys)
x_true=np.array(x0,float); x_bad=x_true.copy(); x_bad[1]=-5.0
import copy
print('chi2 at truth  :',E._chi2(x_true,keys,copy.deepcopy(cfg),q,I,dI))
print('chi2 at width=-5:',E._chi2(x_bad,keys,copy.deepcopy(cfg),q,I,dI),'(model all NaN)')
