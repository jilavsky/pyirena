import os, sys, numpy as np
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='offscreen'; os.environ['PYIRENA_STATE_DIR']='/tmp/pyirena_review/gui_data/state'
from pyirena.gui._qt import QApplication, QMessageBox
app=QApplication.instance() or QApplication([])
QMessageBox.warning=staticmethod(lambda *a,**k: print("WARN:",a[1:]))
QMessageBox.critical=staticmethod(lambda *a,**k: print("CRIT:",a[1:]))
QMessageBox.information=staticmethod(lambda *a,**k: print("INFO:",a[1:]))
from pyirena.io.nxcansas_unified import create_nxcansas_file
from pyirena.io.hdf5 import readGenericNXcanSAS
d=Path('/tmp/pyirena_review/gui_data/m'); 
for sub in ('u','s','out'): (d/sub).mkdir(exist_ok=True)
def mk(p,q,I): 
    if p.exists(): p.unlink()
    create_nxcansas_file(p,q,I,error=0.05*I,sample_name=p.stem)
q1=np.geomspace(1e-3,0.05,80); q2=np.geomspace(0.01,0.5,80)
f=lambda q,a: a*np.exp(-(40*q)**2/3)+a*1e-6*q**-2+0.1
mk(d/'u'/'A_0001.h5',q1,f(q1,10)); mk(d/'s'/'A_0001.h5',q2,2*f(q2,10))
mk(d/'u'/'B_0002.h5',q1,f(q1,1000)); mk(d/'s'/'B_0002.h5',q2,2*f(q2,1000))
from pyirena.gui.data_merge_panel import DataMergePanel
p=DataMergePanel()
p._ds1.set_folder(str(d/'u')); p._ds2.set_folder(str(d/'s'))
def item(sel,name):
    fl=sel.file_list
    for i in range(fl.count()):
        if fl.item(i).text()==name: return fl.item(i)
    raise SystemExit(f"no {name} in {[fl.item(i).text() for i in range(fl.count())]}")
p._on_ds1_double_clicked(item(p._ds1,'A_0001.h5')); p._on_ds2_double_clicked(item(p._ds2,'A_0001.h5'))
p._out_folder=str(d/'out')
p._optimize_merge()
print("status:",p._status.text())
# user now loads sample B as DS1 and DS2 and presses Save without re-optimizing
p._on_ds1_double_clicked(item(p._ds1,'B_0002.h5')); p._on_ds2_double_clicked(item(p._ds2,'B_0002.h5'))
print("save enabled:",p._save_btn.isEnabled())
p._save_merged()
print("status:",p._status.text())
r=readGenericNXcanSAS(str(d/'out'),'B_0002_merged.h5') if (d/'out'/'B_0002_merged.h5').exists() else None
print(os.listdir(d/'out'))
if r: print("B_0002_merged first I:",r['Intensity'][0]," expected ~",f(q1,1000)[0]," sample A value:",f(q1,10)[0])
