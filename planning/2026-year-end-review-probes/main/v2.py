import numpy as np
from pyirena.core import scattering_contrast as sc, data_merge as dm
import inspect
print([n for n in dir(sc) if n.startswith('compute')])
try:
    for f in ('D2O','H2O'):
        a=sc.compute_anomalous(f,1.1,12.0) if 'compute_anomalous' in dir(sc) else None
        print(f, {k:v for k,v in (a if isinstance(a,dict) else getattr(a,'__dict__',{})).items() if 'sld' in k.lower() or 'mu' in k.lower()} )
except Exception as e: print('ERR',repr(e)); print(inspect.signature(sc.compute_anomalous))
print('css_sphere_by_core'.startswith('cs_'))
