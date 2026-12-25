import numpy as np, h5py, logging, traceback, shutil
logging.disable(logging.CRITICAL)
from pathlib import Path
from pyirena.io.nxcansas_unified import create_nxcansas_file, save_unified_fit_results
from pyirena.io.h5xp_extractor import batch_extract_to_h5xp
d=Path('/tmp/pyirena_review/io/h5xp'); shutil.rmtree(d); d.mkdir()
q=np.geomspace(0.001,0.2,100); I=10*np.exp(-(40*q)**2/3)+0.1; e=0.05*I
def mk(name, levels=None, bg=0.1):
    p=d/name; create_nxcansas_file(p,q,I,e,sample_name=p.stem)
    if levels:
        save_unified_fit_results(p,q,I,I,I*0,levels,bg,1.0,len(levels),error=e)
    return p
A=mk('A_nofit.h5')
B=mk('B_1level.h5',[dict(G=1.,Rg=111.,B=1e-4,P=4.)], bg=0.2)
C=mk('C_2level.h5',[dict(G=1.,Rg=222.,B=1e-4,P=4.),dict(G=5.,Rg=2222.,B=1e-6,P=3.)], bg=0.3)
out=d/'out.h5xp'
batch_extract_to_h5xp([A,B,C], out, overwrite=True)
with h5py.File(out,'r') as f:
    g=f['Packed Data/Results']
    for t in g:
        names=[n.decode() if isinstance(n,bytes) else n for n in g[t]['SampleNames'][()]]
        print(t, names)
        for k in g[t]:
            if k!='SampleNames' and (k.startswith('Rg') or k in ('background','Background','chi_squared') or 'ack' in k):
                print('   ',k, g[t][k][()])
# 2: no results but filename metadata
A2=mk('S_25C.h5')
try:
    batch_extract_to_h5xp([A2], d/'out2.h5xp', overwrite=True); print('ok no results')
except Exception as ex: print('EXC', type(ex).__name__, ex)
# 3: illegal igor names / collisions
(d/'sub').mkdir()
P1=mk("it's;odd \"x\".h5"); 
P2=d/'sub'/'B_1level.h5'; shutil.copy(C, P2)
s=batch_extract_to_h5xp([B,P2,P1], d/'out3.h5xp', overwrite=True)
print([x['folder'] for x in s])
with h5py.File(d/'out3.h5xp','r') as f:
    print(list(f['Packed Data/SAXS'].keys()))
    print('SampleNames', f['Packed Data/Results/Unified Fit/SampleNames'][()])
    k=[k for k in f['Packed Data/Results/Unified Fit'] if k.startswith('Rg')]
    print({kk: f['Packed Data/Results/Unified Fit'][kk][()] for kk in k})
