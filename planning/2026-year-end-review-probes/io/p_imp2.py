import numpy as np, h5py, logging
logging.disable(logging.CRITICAL)
from pyirena.io.hdf5 import readGenericNXcanSAS, list_nxcansas_datasets
d='/tmp/pyirena_review/io/imp/out/USAXS'
r=readGenericNXcanSAS(d,'S3.h5'); print('dsm I[3..6]',r['Intensity'][3:6], r['slit_length'])
r=readGenericNXcanSAS(d,'S3.h5',prefer_slit_smeared=True); print('smr', r['Intensity'][0], r['slit_length'], r['is_slit_smeared'])
# batch load -> what happens w/ NaN
from pyirena.batch._common import _load_data
x=_load_data(d+'/S3.h5'); print(np.isnan(x['Intensity']).sum(), (x['Intensity']<0).sum())
