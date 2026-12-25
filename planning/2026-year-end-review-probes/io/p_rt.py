import numpy as np, h5py, logging, shutil, inspect
logging.disable(logging.CRITICAL)
from pathlib import Path
from pyirena.io.nxcansas_unified import create_nxcansas_file, save_unified_fit_results, load_unified_fit_results
from pyirena.io.results import load_result
from pyirena.io.ascii_export import export_dataset_to_ascii
d=Path('/tmp/pyirena_review/io/rt'); shutil.rmtree(d,ignore_errors=True); d.mkdir()
q=np.geomspace(0.001,0.2,100); I=10*np.exp(-(40*q)**2/3)+0.1; e=0.02*I
p=d/'u.h5'; create_nxcansas_file(p,q,I,e,sample_name='s')
lv=[dict(G=1.,Rg=np.float32(111.),B=1e-4,P=4.,K=np.int64(1),correlated=True,link_B=np.bool_(False),ETA=50.,PACK=1.2)]
save_unified_fit_results(p,q,I,I,I*0,lv,0.1,1.0,1,error=e,uncertainties={'levels':[{'G':0.1,'Rg':3.0}],'background':0.007})
r=load_unified_fit_results(p)
print('top keys w/ err:', [k for k in r if 'err' in k]); print('level:', r['levels'][0])
print('load_result background_err =', load_result(p,'unified_fit')['background_err'], '(saved 0.007)')
with h5py.File(p,'r') as f: print('on disk background_err =', f['entry/unified_fit_results/background_err'][()])
# ascii: missing I@uncertainties
with h5py.File(p,'a') as f: del f['entry/s/sasdata/I'].attrs['uncertainties']
export_dataset_to_ascii(p, d/'out'); L=open(d/'out'/'u.dat').read().splitlines()
print(L[-1], '| true dI = %.7g'%e[-1]); print([l for l in L if 'Notes' in l])
# modeling err
from pyirena.io import nxcansas_modeling as nm
src=inspect.getsource(nm.load_modeling_results); print('modeling loader mentions _err:', '_err' in src)
# waxs peaks_std shorter
from pyirena.io.nxcansas_waxs_peakfit import save_waxs_peakfit_results, load_waxs_peakfit_results
pk=lambda q0: {'shape':'Gauss','A':{'value':1.0},'Q0':{'value':q0},'FWHM':{'value':0.01}}
res={'peaks':[pk(0.05),pk(0.1)],'peaks_std':[{}],'bg_shape':'Constant','bg_params':{},'bg_params_std':{},'chi2':1.,'reduced_chi2':1.,'dof':1,'I_model':I}
try:
    save_waxs_peakfit_results(p, res, q, intensity_data=I, intensity_error=e)
    w=load_waxs_peakfit_results(p); print('waxs n_peaks attr', w['n_peaks'], 'peaks loaded', len(w['peaks']))
except Exception as ex: print('waxs EXC', type(ex).__name__, ex)
