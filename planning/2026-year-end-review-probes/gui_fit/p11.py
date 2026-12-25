import os, sys, tempfile, shutil
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np
from pyirena.gui._qt import QApplication
app = QApplication.instance() or QApplication([])
from pyirena.gui.modeling_panel import ModelingPanel
rng = np.random.default_rng(0)
p = ModelingPanel()
q = np.sort(10**rng.uniform(-3.5, -0.3, 500)); I = 1e-2*q**-3+0.1
p.set_data(q, I, 0.03*I, 'f', filepath='')
a,b = p.graph.get_q_range(); print('default', repr(q[0]), repr(a), repr(q[-1]), repr(b), type(p.graph._cursor_left_line.getPos()[0]))
lo=hi=0
for i in range(0, 490, 3):
    p.graph.set_q_range(q[i], q[i+5]); a,b = p.graph.get_q_range(); lo += a > q[i]; hi += b < q[i+5]
print('modeling set_q_range on exact points: lower excluded', lo, 'upper excluded', hi, 'of', len(range(0,490,3)))
# default full range across many grids, python-level check
lo=hi=0
for k in range(300):
    q = np.sort(10**rng.uniform(-3.5, -0.3, 50)); 
    lo += 10**float(np.log10(float(q.min()))) > q.min(); hi += 10**float(np.log10(float(q.max()))) < q.max()
print('pure float round trip of data min/max over 300 grids: lower excluded', lo, 'upper excluded', hi)
