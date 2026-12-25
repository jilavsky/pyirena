import os, numpy as np, logging
os.environ['PYIRENA_STATE_DIR']='/tmp/pyirena_review/io/state2'; os.makedirs(os.environ['PYIRENA_STATE_DIR'],exist_ok=True)
logging.disable(logging.CRITICAL)
from pyirena.batch.simple import fit_simple
d='/tmp/pyirena_review/io/desc'
q=np.geomspace(0.002,0.3,200); 
I=50*np.exp(-(60*q)**2/3)*(q<0.02)+ (q>=0.02)*50*np.exp(-(60*0.02)**2/3)*(0.02/q)**4 + 0.0
I=I+1e-3; e=0.03*I
np.savetxt(d+'/asc.dat', np.c_[q,I,e]); np.savetxt(d+'/desc.dat', np.c_[q,I,e][::-1])
for model, kw in (('Invariant',{}),('Guinier',dict(q_min=0.002,q_max=0.02)),('Porod',dict(q_min=0.05,q_max=0.3))):
    for f in ('asc.dat','desc.dat'):
        try:
            r=fit_simple(d+'/'+f, {'model':model}, verbose=False, save_to_nexus=False, **kw)
            print(model, f, None if r is None else (r.get('success'), {k:float('%.5g'%v) for k,v in r['params'].items()}, {k:float('%.5g'%v) for k,v in (r.get('derived') or {}).items()}))
        except Exception as ex: print(model,f,'EXC',type(ex).__name__,ex)
