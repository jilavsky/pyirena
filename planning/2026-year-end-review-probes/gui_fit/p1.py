import os, sys, shutil, tempfile
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np, h5py
from pyirena.gui._qt import QApplication, QMessageBox
app = QApplication.instance() or QApplication([])
from pyirena.gui.unified_fit import UnifiedFitPanel
D='/tmp/pyirena_review/gui_fit/data/'
w = tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/data')
A = shutil.copy(D+'spheres_Rg100.h5', w); B = shutil.copy(D+'spheres_Rg50.h5', w)
p = UnifiedFitPanel()
assert p.data_loader.load_path(A)
lw = p.level_widgets[0]
print('initial', {k:v for k,v in lw.get_parameters().items() if k in('G','Rg','B','P')}, p.graph_window.get_cursor_range())
lw.g_fit.setChecked(True); lw.rg_fit.setChecked(True); lw.b_fit.setChecked(True)
# --- probe 1: load other file while fit is running
p.run_fit()
print('busy', p._jobs.busy, 'loader enabled', p.data_loader.isEnabled())
assert p.data_loader.load_path(B)
print('after load: fit_result', p.fit_result)
p._jobs.wait()
print('after fit done: file', os.path.basename(p.data['filepath']), 'fit_result set:', p.fit_result is not None,
      'Rg', lw.get_parameters()['Rg'], 'chi2', p.fit_result and p.fit_result.get('chi_squared'))
ok = p.store_results_to_file()
print('store ok', ok)
from pyirena.io.nxcansas_unified import load_unified_fit_results
r = load_unified_fit_results(B)
print('stored in B: chi2', r.get('chi_squared'), 'Rg', r['levels'][0]['Rg'])
