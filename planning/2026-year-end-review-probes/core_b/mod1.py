import numpy as np, warnings
from pyirena.core import modeling as M
E=M.ModelingEngine()
# --- 1 cache key
q=np.logspace(-3,0,200)
cfg=M.ModelingConfig(populations=[M.SizeDistPopulation()], background=0)
I1=E.total_intensity(cfg,q)[0]
q2=q.copy(); q2[2:]=q[2:]*1.5   # same first 2 pts, same length, different grid
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter('always')
    I2=E.total_intensity(cfg,q2)[0]
I2f=M.ModelingEngine().total_intensity(cfg,q2)[0]
print('cache same-len: max rel err', np.max(np.abs(I2/I2f-1)), 'identical to old curve?', np.allclose(I2,I1))
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter('always')
    try:
        I3,idx,_,_=E.total_intensity(cfg,q[:150])
    except Exception as e: print("ERR",e); I3=np.zeros(1); idx=[]
    print('cache shorter grid: pops kept', idx, 'I max', I3.max(), [str(x.message) for x in w])
# --- 2 NaN residual
gp=M.GuinierPorodPopulation(s1=3.5)
cfg2=M.ModelingConfig(populations=[gp])
Iobs=1/q; 
x0,lo,hi,keys=E._pack_params(cfg2)
print('GP s1=3.5 model finite?', np.isfinite(M._guinier_porod_intensity(q,gp)).sum(), 'chi2=',E._chi2(np.array(x0),keys,cfg2,q,Iobs,0.05*Iobs))
# --- 3 PY hard sphere check
def py_ref(q,R,phi):
    A=2*q*R
    a=(1+2*phi)**2/(1-phi)**4; b=-6*phi*(1+phi/2)**2/(1-phi)**4; g=phi*a/2
    G=(a*(np.sin(A)-A*np.cos(A))/A**2 + b*(2*A*np.sin(A)+(2-A**2)*np.cos(A)-2)/A**3
       + g*(-A**4*np.cos(A)+4*((3*A**2-6)*np.cos(A)+(A**3-6*A)*np.sin(A)+6))/A**5)
    return 1/(1+24*phi*G/A)
s=M._hard_sphere_sf(q,50.,0.3); print('PY max rel diff', np.max(np.abs(s/py_ref(q,50.,0.3)-1)), 'S(0)',s[0],(1-.3)**4/(1+.6)**2)
