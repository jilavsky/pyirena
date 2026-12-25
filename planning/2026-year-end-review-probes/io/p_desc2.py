import os, numpy as np, logging, shutil
os.environ['PYIRENA_STATE_DIR']='/tmp/pyirena_review/io/state2'
logging.basicConfig(level=logging.ERROR)
from pathlib import Path
from pyirena.io.text_import import ensure_nxcansas_sibling
from pyirena.batch.manipulate import manipulate_data
from pyirena.io.hdf5 import readGenericNXcanSAS
d=Path('/tmp/pyirena_review/io/desc2'); shutil.rmtree(d,ignore_errors=True); d.mkdir()
q=np.geomspace(0.002,0.3,200); I=100*q**-1.0; e=0.03*I
qb=np.geomspace(0.0015,0.35,150); Ib=10*qb**-1.0; eb=0.03*Ib      # buffer on another grid
res={}
for tag,sl in (('asc',slice(None)),('desc',slice(None,None,-1))):
    np.savetxt(d/f's_{tag}.dat', np.c_[q,I,e][sl]); np.savetxt(d/f'b_{tag}.dat', np.c_[qb,Ib,eb][sl])
    hs=ensure_nxcansas_sibling(d/f's_{tag}.dat'); hb=ensure_nxcansas_sibling(d/f'b_{tag}.dat')
    r=manipulate_data(hs,'subtract',{}, buffer_file=hb, output_folder=d/f'out_{tag}', verbose=False)
    print(tag, r and {k:r[k] for k in ('success','message') if k in r})
    if r and r.get('output_file'):
        o=Path(r['output_file']); x=readGenericNXcanSAS(str(o.parent),o.name)
        i=np.argsort(x['Q']); res[tag]=(x['Q'][i],x['Intensity'][i]); print('  n=',len(i),'I at Q~0.01:', np.interp(0.01,x['Q'][i],x['Intensity'][i]), 'expected', 90/0.01)
hs=d/'s_asc.h5'; hb=d/'b_desc.h5'
r=manipulate_data(hs,'subtract',{}, buffer_file=hb, output_folder=d/'out_mixed', verbose=False)
print('mixed', r and r.get('message'))
if r and r.get('output_file'):
    o=Path(r['output_file']); x=readGenericNXcanSAS(str(o.parent),o.name)
    for qq in (0.005,0.01,0.1): print('  Q=%g I=%.6g expected %.6g'%(qq, np.interp(qq,x['Q'],x['Intensity']), 90/qq))
