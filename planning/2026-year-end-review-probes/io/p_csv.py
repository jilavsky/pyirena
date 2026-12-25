import os, numpy as np, logging
os.environ['PYIRENA_STATE_DIR']='/tmp/pyirena_review/io/state2'
logging.basicConfig(level=logging.ERROR)
from pyirena.batch._common import _load_data
d='/tmp/pyirena_review/io/desc'
q=np.geomspace(0.002,0.3,50); I=1/q; 
np.savetxt(d+'/c.csv', np.c_[q,I,0.03*I], delimiter=',')
np.savetxt(d+'/c.DAT', np.c_[q,I,0.03*I])
np.savetxt(d+'/c.qrs', np.c_[q,I,0.03*I])
for f in ('c.csv','c.DAT'):
    x=_load_data(d+'/'+f); print(f, None if x is None else len(x['Q']))
from pyirena.core import file_types
print([n for n in dir(file_types) if not n.startswith('_')])
