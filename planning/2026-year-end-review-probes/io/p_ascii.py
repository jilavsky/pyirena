import numpy as np, h5py, logging, traceback
logging.disable(logging.CRITICAL)
from pathlib import Path
from pyirena.io.nxcansas_unified import create_nxcansas_file
from pyirena.io.ascii_export import export_dataset_to_ascii
from pyirena.io.hdf5 import readGenericNXcanSAS
from pyirena.io._nxcansas_common import append_smr_entry
d=Path('/tmp/pyirena_review/io/asc')
q=np.geomspace(0.001,0.2,100); I=10*np.exp(-(40*q)**2/3)+0.1; e=0.05*I
def run(name, **kw):
    try:
        m=export_dataset_to_ascii(d/name, d/'out', **kw); print(name,'->',m)
        return m
    except Exception as ex:
        print(name,'-> EXC', type(ex).__name__, ex)
# 1 non-ascii sample title
create_nxcansas_file(d/'uml.h5', q, I, e, sample_name='Müller_25°C')
run('uml.h5')
p = d/'out'/'uml.dat'
print(' partial file exists:', p.exists(), p.stat().st_size if p.exists() else None)
# 2 missing uncertainties attr (Idev present)
create_nxcansas_file(d/'nounc.h5', q, I, e, sample_name='s')
with h5py.File(d/'nounc.h5','a') as f:
    del f['entry/s/sasdata/I'].attrs['uncertainties']
r=readGenericNXcanSAS(str(d),'nounc.h5'); print(' reader Error[0]=',r['Error'][0])
run('nounc.h5'); print(open(d/'out'/'nounc.dat').read().splitlines()[-1], '(expected dI=%g)'%e[-1])
# 3 Igor style: SASentry as NXentry, bytes attrs
with h5py.File(d/'igor.h5','w') as f:
    en=f.create_group('sasentry01'); en.attrs['NX_class']=np.bytes_('NXentry'); en.attrs['canSAS_class']=np.bytes_('SASentry')
    en.create_dataset('definition', data=np.array([b'NXcanSAS']))
    sd=en.create_group('sasdata01'); sd.attrs['NX_class']=np.bytes_('NXdata'); sd.attrs['canSAS_class']=np.bytes_('SASdata')
    sd.attrs['signal']=np.bytes_('I'); sd.attrs['I_axes']=np.bytes_('Q')
    sd.create_dataset('I',data=I).attrs['uncertainties']=np.bytes_('Idev'); sd.create_dataset('Q',data=q); sd.create_dataset('Idev',data=e)
r=readGenericNXcanSAS(str(d),'igor.h5'); print(' reader ok n=',len(r['Q']))
run('igor.h5')
# 4 slit-smeared modeling fit exported against desmeared data
create_nxcansas_file(d/'smr.h5', q, I, e, sample_name='s')
append_smr_entry(d/'smr.h5','s', q, 3*I, 3*e, 0.03)
with h5py.File(d/'smr.h5','a') as f:
    g=f.create_group('entry/modeling_results'); g.attrs['timestamp']='t'; g.attrs['slit_length']=0.03; g.attrs['data_is_slit_smeared']=True
    g.create_dataset('chi_squared',data=1.0); g.create_dataset('model_q',data=q); g.create_dataset('model_I',data=3*I)
m=run('smr.h5', model_flags={'mod':True})
L=[l for l in open(d/'out'/'smr_modQI.dat') if not l.startswith('#')]
print(' modQI first row (Q I_model I_data dI):', L[0].strip(), ' -> fit was on smeared data 3*I=',3*I[0])
print([l for l in open(d/'out'/'smr_modQI.dat') if 'slit' in l.lower() or 'group' in l.lower()])
