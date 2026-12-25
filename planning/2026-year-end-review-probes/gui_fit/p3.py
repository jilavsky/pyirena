import os, sys, shutil, tempfile, json
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np, h5py
from pyirena.gui._qt import QApplication, QMessageBox
QMessageBox.critical = staticmethod(lambda *a, **k: print('MSGBOX critical', a[1:]))
QMessageBox.warning = staticmethod(lambda *a, **k: print('MSGBOX warning', a[1:]))
app = QApplication.instance() or QApplication([])
from pyirena.gui.simple_fits_panel import SimpleFitsPanel
D='/tmp/pyirena_review/gui_fit/data/'
w = tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/data')
A = shutil.copy(D+'test1.h5', w)
p = SimpleFitsPanel()
print('loaded', p.data_loader.load_path(A), len(p.data['Q']), p.data['Q'].min(), p.data['Q'].max(), 'nx', p.data['is_nxcansas'])
for model in ('Sphere','Guinier'):
    p.model_combo.setCurrentText(model)
    q = p.data['Q']
    p.graph_window.set_cursor_range(q[5], q[len(q)//2])
    before = dict(p.model.params)
    p._run_fit(); p._jobs.wait()
    if p.fit_result is None: print(model,'fit failed'); continue
    print(model, 'pre-fit', before)
    print('  fitted      ', p.fit_result['params'])
    print('  model.params', p.model.params)
    print('  state params', p._collect_state()['params'])
    n_fit = len(p.fit_result['q'])
    # move cursors then store
    p.graph_window.set_cursor_range(q[5], q[len(q)//4])
    print('  store', p._store_results())
    with h5py.File(A,'r') as f:
        g = f['entry/simple_fit_results']
        print('  stored datasets', {k: g[k].shape for k in g if hasattr(g[k],'shape') and g[k].shape}, 'n_fit', n_fit)
        cfg = g.attrs.get('_pyirena_config') or f['entry'].attrs.get('_pyirena_config')
        for k in g.attrs: 
            if 'q_m' in k.lower(): print('   attr', k, g.attrs[k])
