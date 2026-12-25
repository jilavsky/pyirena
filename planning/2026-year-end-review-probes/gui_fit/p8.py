import os, sys, shutil, tempfile, time
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np
from pyirena.gui._qt import QApplication
app = QApplication.instance() or QApplication([])
from pyirena.gui.sizes_panel import SizesFitPanel
from pyirena.io.nxcansas_sizes import load_sizes_results
D='/tmp/pyirena_review/gui_fit/data/'
w = tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/data')
A = shutil.copy(D+'test1.h5', w)
p = SizesFitPanel(); p.data_loader.load_path(A)
q = p.data['Q']; p.graph_window.set_cursor_range(q[100], q[400])
p.run_fit(); p._jobs.wait()
r0 = p.fit_result
print('fit: contrast', p.sizes.contrast, 'Vf', r0['volume_fraction'], 'r range', p.sizes.r_min, p.sizes.r_max, 'method', p.sizes.method, 'Q', q[100], q[400])
# user edits controls after the fit, does not refit, then stores
p.contrast_edit.setText('100'); p.rmin_edit.setText('5'); p.method_combo.setCurrentText('maxent')
p.graph_window.set_cursor_range(q[150], q[300])
print('store', p.store_results_to_file())
s = load_sizes_results(A)
keys = ('contrast','volume_fraction','r_min','method','cursor_q_min','cursor_q_max','q_min','q_max')
print('stored:', {k: s.get(k) for k in keys if k in s}, 'r_grid[0]', s['r_grid'][0], 'Q stored', s['Q'][0], s['Q'][-1])
# Load-setup path: _apply_state with data loaded
st = p._collect_state(); st['cursor_q_min']=float(q[200]); st['cursor_q_max']=float(q[250])
p._apply_state(st)
print('after _apply_state with data loaded: cursors', p.graph_window.get_cursor_range(), 'wanted', q[200], q[250])
