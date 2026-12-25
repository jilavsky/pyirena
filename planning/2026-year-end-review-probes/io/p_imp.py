import numpy as np, h5py, logging, shutil
logging.disable(logging.CRITICAL)
from pathlib import Path
from pyirena.io.h5xp_writer import create_h5xp, write_iq_data, _write_wave
from pyirena.io.pxp_to_nexus import extract_h5xp_to_nexus
from pyirena.io.hdf5 import readGenericNXcanSAS
d=Path('/tmp/pyirena_review/io/imp'); shutil.rmtree(d, ignore_errors=True); d.mkdir()
q=np.geomspace(0.001,0.2,50); I=10*np.exp(-(40*q)**2/3)+0.1; e=0.05*I
with create_h5xp(d/'x.h5xp', overwrite=True) as f:
    # root-level sample folder with QRS waves
    g=f.require_group('Packed Data/MySample')
    for n,a in (('q_MySample',q),('r_MySample',I),('s_MySample',e)): _write_wave(g,n,a,'')
    # nested: root:ImportedData:S2  (2 levels, no technique)
    g=f.require_group('Packed Data/ImportedData/S2')
    for n,a in (('q_S2',q),('r_S2',2*I),('s_S2',2*e)): _write_wave(g,n,a,'')
    # QRS without error wave
    g=f.require_group('Packed Data/SAXS/NoErr')
    for n,a in (('q_NoErr',q),('r_NoErr',I)): _write_wave(g,n,a,'')
    # USAXS with NaN and negative
    I2=I.copy(); I2[3]=np.nan; I2[5]=-1
    g=f.require_group('Packed Data/USAXS/S3')
    for n,a in (('DSM_Qvec',q),('DSM_Int',I2),('DSM_Error',e)): _write_wave(g,n,a,'SlitLength=0.03;')
    for n,a in (('SMR_Qvec',q),('SMR_Int',3*I),('SMR_Error',e)): _write_wave(g,n,a,'SlitLength=0.03;Wname=SMR_Int;')
r=extract_h5xp_to_nexus(d/'x.h5xp', d/'out')
for x in r.files: print(x.source_path, x.technique, x.status, x.output_path and str(x.output_path).replace(str(d),''), x.message)
