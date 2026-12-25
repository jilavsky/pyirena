import os, sys, shutil, tempfile, time
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np
from pyirena.gui._qt import QApplication, QMessageBox
app = QApplication.instance() or QApplication([])
D='/tmp/pyirena_review/gui_fit/data/'
w = tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/data')
A = shutil.copy(D+'spheres_Rg100.h5', w); B = shutil.copy(D+'spheres_Rg50.h5', w)
def pump(cond, t=60):
    t0=time.time()
    while not cond() and time.time()-t0<t: app.processEvents(); time.sleep(0.01)
# ---- 1. Series click while a manual fit is running (Unified)
from pyirena.gui.unified_fit import UnifiedFitPanel
from pyirena.io.nxcansas_unified import load_unified_fit_results
p = UnifiedFitPanel(); p.data_loader.load_path(A)
lw = p.level_widgets[0]; lw.g_fit.setChecked(True); lw.rg_fit.setChecked(True); lw.b_fit.setChecked(True)
dr = p._series_drawer; wk = dr._walker
res = []
wk.file_finished.connect(lambda path, ok, msg: res.append((os.path.basename(path), ok, msg)))
p.run_fit()                       # manual Fit on file A
print('manual fit running:', p._jobs.busy, '| drawer list enabled:', dr.file_list.isEnabled())
wk.run([B], 'fit_store')          # what a click on file B in the drawer does
pump(lambda: not wk.busy)
print('series outcome', res)
r = load_unified_fit_results(B)
print('stored in', os.path.basename(B), ': Rg', r['levels'][0]['Rg'], 'chi2', r['chi_squared'], ' (A alone: Rg 66.0 chi2 23956.68; B alone: Rg 2110 chi2 1181.71)')
# ---- 2. manual slit length lost on load / series restore
T = shutil.copy(D+'spheres_Rg100.dat', w)
p = UnifiedFitPanel(); p.data_loader.load_path(T)
p.slit_smear_check.setChecked(True); p.slit_length_edit.setText('0.03'); p._on_slit_length_edited()
print('slit before:', p.slit_active(), p.model.use_slit_smearing, p.model.slit_length)
snap = p.series_snapshot(); print('snapshot slit keys', snap['use_slit_smearing'], snap['slit_length'])
p.series_restore(snap); p.series_load(T)
print('slit after restore+load of same kind of file:', p.slit_active(), p.model.use_slit_smearing, p.model.slit_length)
