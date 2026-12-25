import os, sys, tempfile, shutil
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np
from pyirena.gui._qt import QApplication
app = QApplication.instance() or QApplication([])
from pyirena.gui.sizes_panel import SizesFitPanel
w = tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/data'); A = shutil.copy('/tmp/pyirena_review/gui_fit/data/test1.h5', w)
p = SizesFitPanel(); p.data_loader.load_path(A)
q = p.data['Q']; p.graph_window.set_cursor_range(q[100], q[400])
cr = p.graph_window.get_cursor_range(); print(repr(q[100]), repr(cr[0]), repr(q[400]), repr(cr[1]))
qf, If, ef = p._get_q_filtered_data(); print('filtered n', len(qf), 'expected 301', qf[0], qf[-1])
lo=hi=0
for i in range(0, 500, 3):
    p.graph_window.set_cursor_range(q[i], q[min(i+5, 509)]); a,b = p.graph_window.get_cursor_range()
    lo += a > q[i]; hi += b < q[min(i+5,509)]
print('sizes: of 167 exact-on-point cursor placements, lower point excluded', lo, 'upper excluded', hi)
