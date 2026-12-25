import os, shutil, numpy as np
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='offscreen'; os.environ['PYIRENA_STATE_DIR']='/tmp/pyirena_review/gui_data/state'
from pyirena.gui._qt import QApplication, QMessageBox
app=QApplication.instance() or QApplication([])
QMessageBox.warning=staticmethod(lambda *a,**k: print("WARN:",a[1:]))
from pyirena.io.nxcansas_unified import create_nxcansas_file
from pyirena.io._nxcansas_common import append_dql
from pyirena.io.hdf5 import readGenericNXcanSAS
d=Path('/tmp/pyirena_review/gui_data/dm'); shutil.rmtree(d,ignore_errors=True); (d/'out').mkdir(parents=True)
q=np.geomspace(1e-3,0.2,100); f=lambda a: a*np.exp(-(40*q)**2/3)+0.1
def mk(n,I,sl=0):
    create_nxcansas_file(d/n,q,I,error=0.05*I,sample_name=Path(n).stem)
    if sl: append_dql(d/n,sl)
mk('A_0001.h5',f(10)); mk('B_0002.h5',f(1000))
mk('smr_sample.h5',f(10),0.02); mk('smr_buffer.h5',np.full_like(q,0.05),0.02); mk('pin_buffer.h5',np.full_like(q,0.05))
from pyirena.gui import data_manipulation_panel as M
p=M.DataManipulationPanel(); p._fb.set_folder(str(d)); p._out_folder=str(d/'out')
fl=p._fb.file_list
def it(n):
    for i in range(fl.count()):
        if fl.item(i).text()==n: return fl.item(i)
    raise SystemExit([fl.item(i).text() for i in range(fl.count())])
# --- 1: stale preview saved under another file's name
p._tabs.setCurrentIndex(M._TAB_SCALE); p._scale_I_edit.setText("2")
fl.clearSelection(); it('A_0001.h5').setSelected(True); p._on_file_double_clicked(it('A_0001.h5')); p._auto_update()
fl.clearSelection(); it('B_0002.h5').setSelected(True)      # user clicks another file
print("save enabled:",p._save_btn.isEnabled()); p._apply_and_save(); print(p._status.text())
r=readGenericNXcanSAS(str(d/'out'),'B_0002_scaled.h5')
print("B_0002_scaled I[0] =",r['Intensity'][0]," expected 2*B =",2*f(1000)[0]," (2*A =",2*f(10)[0],")")
# --- 2: subtract preview->save of slit-smeared pair
p._tabs.setCurrentIndex(M._TAB_SUBTRACT); p._sub_auto_chk.setChecked(False); p._sub_scale_edit.setText("1")
for buf in ('smr_buffer.h5','pin_buffer.h5'):
    fl.clearSelection(); it('smr_sample.h5').setSelected(True); p._set_buffer(buf)
    p._preview_subtract(); print(buf,'->',p._status.text()); p._apply_and_save(); print(p._status.text())
    out=[x for x in os.listdir(d/'out') if x.startswith('smr_sample')][0]
    r=readGenericNXcanSAS(str(d/'out'),out)
    print("  reopened:",out,"is_slit_smeared=",r.get('is_slit_smeared'),"slit_length=",r.get('slit_length'))
    # batch path for comparison
    res=p._run_operation(M._TAB_SUBTRACT,'smr_sample.h5'); print("  batch path:", None if res is None else res.metadata.get('slit_length'), '|', p._status.text())
src=readGenericNXcanSAS(str(d),'smr_sample.h5'); print("source:",src.get('is_slit_smeared'),src.get('slit_length'))
