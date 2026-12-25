import os, sys, tempfile, shutil
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np
from pyirena.gui._qt import QApplication
app = QApplication.instance() or QApplication([])
from pyirena.gui.sizes_panel import SizesFitPanel
from pyirena.gui.simple_fits_panel import SimpleFitsPanel
from pyirena.gui.carbon_fit_panel import CarbonFitPanel
from pyirena.gui.waxs_peakfit_panel import WAXSPeakFitPanel
rng = np.random.default_rng(0)
def test(name, make, setd, getr, N=60):
    lo=hi=0
    for k in range(N):
        p = make()
        q = np.sort(10**rng.uniform(-3.5, -0.3, 80)); I = 1e-2*q**-3+0.1
        setd(p, q, I); r = getr(p)
        if r is None or r[0] is None: print(name, 'no range'); return
        n = int(((q>=r[0])&(q<=r[1])).sum())
        lo += r[0] > q[0]; hi += r[1] < q[-1]
    print(f'{name}: first load, default cursors: range starts above data min {lo}/{N}, ends below data max {hi}/{N}; last example {r[0]!r} vs {q[0]!r}')
test('sizes', SizesFitPanel, lambda p,q,I: p.set_data(q,I,0.03*I), lambda p: p.graph_window.get_cursor_range())
test('simple', SimpleFitsPanel, lambda p,q,I: p.set_data(q,I,0.03*I), lambda p: p.graph_window.get_cursor_range())
test('carbon', CarbonFitPanel, lambda p,q,I: p.set_data(q,I,0.03*I), lambda p: p.graph_window.get_cursor_range(), N=10)
test('waxs', WAXSPeakFitPanel, lambda p,q,I: p.set_data(q,I,0.03*I), lambda p: p._graph.get_q_range(), N=20)
