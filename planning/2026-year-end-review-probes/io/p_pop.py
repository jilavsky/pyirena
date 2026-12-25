import numpy as np, h5py, logging, shutil
logging.disable(logging.CRITICAL)
from pathlib import Path
from pyirena.io.nxcansas_unified import create_nxcansas_file
from pyirena.io.h5xp_extractor import batch_extract_to_h5xp
d=Path('/tmp/pyirena_review/io/pop'); shutil.rmtree(d,ignore_errors=True); d.mkdir()
q=np.geomspace(0.001,0.2,100); I=10*np.exp(-(40*q)**2/3)+0.1; e=0.05*I
r=np.linspace(10,100,20)
for name, pops in (('both.h5',(1,2)),('only2.h5',(2,))):
    create_nxcansas_file(d/name,q,I,e,sample_name='s')
    with h5py.File(d/name,'a') as f:
        g=f.create_group('entry/modeling_results'); g.attrs['timestamp']='t'
        g.create_dataset('chi_squared',data=1.0); g.create_dataset('model_q',data=q); g.create_dataset('model_I',data=I)
        for p in pops:
            pg=g.create_group(f'pop_{p:02d}'); pg.attrs['pop_type']='size_dist'; pg.attrs['population_index']=p
            pg.create_dataset('radius_grid',data=r); pg.create_dataset('volume_dist',data=r*0+p).attrs['units']='x'
            pg.create_dataset('scale',data=0.01*p); pg.create_dataset('model_I',data=I)
    batch_extract_to_h5xp([d/name], d/(name+'.h5xp'), overwrite=True)
    with h5py.File(d/(name+'.h5xp'),'r') as f:
        print(name, [k for k in f['Packed Data/SAXS/'+Path(name).stem] if 'Pop' in k])
        res=f['Packed Data/Results']; print('   results:', {t:[k for k in res[t] if k!='SampleNames'][:12] for t in res})
