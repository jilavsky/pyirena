import os, sys, shutil, tempfile, time
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np
from pyirena.gui._qt import QApplication
app = QApplication.instance() or QApplication([])
from pyirena.gui.modeling_panel import ModelingPanel
p = ModelingPanel()
q1 = np.logspace(-3, np.log10(0.30), 300); I1 = 1e-2*q1**-3+0.1
q2 = np.logspace(-3, np.log10(0.29), 300); I2 = 1e-2*q2**-3+0.1
p.set_data(q1, I1, 0.03*I1, 'file1', filepath='')
p.graph.set_q_range(0.01, 0.295)        # user excludes low Q
p.save_state()                          # what _on_fit_done does after every fit
print('file1 Q range', p.graph.get_q_range())
p.set_data(q2, I2, 0.03*I2, 'file2', filepath='')   # next file ends at 0.29 instead of 0.30
print('file2 Q range', p.graph.get_q_range(), ' data', q2.min(), q2.max())
print('_data_info_for_report:', p._data_info_for_report())
# Unified for comparison
from pyirena.gui.unified_fit import UnifiedFitPanel
u = UnifiedFitPanel(); u.set_data(q1, I1, 0.03*I1); u.graph_window.set_cursor_range(0.01, 0.295)
u.set_data(q2, I2, 0.03*I2); print('unified file2 range', u.graph_window.get_cursor_range())
