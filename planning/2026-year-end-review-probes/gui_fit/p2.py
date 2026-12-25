import os, sys, shutil, tempfile
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np
from pyirena.gui._qt import QApplication, QMessageBox
app = QApplication.instance() or QApplication([])
from pyirena.gui.unified_fit import UnifiedFitPanel
from pyirena.io.nxcansas_unified import load_unified_fit_results
D='/tmp/pyirena_review/gui_fit/data/'
w = tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/data')
A = shutil.copy(D+'spheres_Rg100.h5', w); B = shutil.copy(D+'spheres_Rg50.h5', w)
def fresh(path):
    p = UnifiedFitPanel(); p.data_loader.load_path(path)
    lw = p.level_widgets[0]
    lw.g_fit.setChecked(True); lw.rg_fit.setChecked(True); lw.b_fit.setChecked(True)
    return p, lw
for f in (A,B):
    p, lw = fresh(f); p.run_fit(); p._jobs.wait()
    print('baseline', os.path.basename(f), 'Rg', lw.get_parameters()['Rg'], 'G', lw.get_parameters()['G'], 'chi2', p.fit_result['chi_squared'],
          'model Rg full', p.model.levels[0].Rg, p.model.levels[0].G, p.model.levels[0].B)
# probe 2: fit, revert, store
p, lw = fresh(A); p.run_fit(); p._jobs.wait()
fitted = lw.get_parameters()['Rg']
p.revert_to_backup()
print('after revert: Rg widget', lw.get_parameters()['Rg'], 'fit_result still set', p.fit_result is not None)
p.store_results_to_file()
r = load_unified_fit_results(A)
print('stored after revert: Rg', r['levels'][0]['Rg'], 'chi2', r.get('chi_squared'), '(fitted Rg was', fitted, ')')
# probe 2b: fit, edit a widget (no auto update), store
p, lw = fresh(A); p.run_fit(); p._jobs.wait()
lw.rg_value.setText('500')
p.store_results_to_file()
r = load_unified_fit_results(A)
q = r['Q']; 
from pyirena.core.unified import UnifiedFitModel, UnifiedLevel
print('stored after edit: Rg', r['levels'][0]['Rg'], 'chi2', r.get('chi_squared'), 'keys', [k for k in r.keys()][:20])
# probe 3: precision: stored params vs stored model
p, lw = fresh(A); p.run_fit(); p._jobs.wait()
p.store_results_to_file(); r = load_unified_fit_results(A)
L = r['levels'][0]
m = UnifiedFitModel(num_levels=1); m.levels=[UnifiedLevel(G=L['G'],Rg=L['Rg'],B=L['B'],P=L['P'])]; m.background=r['background']
Im = m.calculate_intensity(np.asarray(r['Q']))
key = 'intensity_model' if 'intensity_model' in r else [k for k in r if 'model' in k.lower()][0]
rel = np.max(np.abs(Im/np.asarray(r[key])-1))
print('stored G,Rg,B,P', L['G'],L['Rg'],L['B'],L['P'], 'full', p.model.levels[0].G, p.model.levels[0].Rg, p.model.levels[0].B, 'max rel diff stored-params-model vs stored model', rel)
# probe 4: apply_state cursor with data loaded
p, lw = fresh(A)
st = p._collect_state(); st['cursor_left']=0.01; st['cursor_right']=0.05
p._apply_state(st)
gw = p.graph_window
print('cursor attr', gw.get_cursor_range(), 'line pos', 10**gw.cursor_left_line.value(), 10**gw.cursor_right_line.value(), 'fields', p.q_range_fields.findChildren(type(lw.g_value))[0].text() if p.q_range_fields.findChildren(type(lw.g_value)) else None)
