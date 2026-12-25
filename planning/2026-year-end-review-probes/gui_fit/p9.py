import os, sys, tempfile
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np
from pyirena.gui._qt import QApplication
app = QApplication.instance() or QApplication([])
from pyirena.gui.modeling_panel import ModelingPanel
p = ModelingPanel()
rng = np.random.default_rng(0); lost_lo = lost_hi = 0; N = 200; ex=None
for k in range(N):
    q = np.sort(10**rng.uniform(-3.5, -0.3, 120)); I = 1e-2*q**-3+0.1
    p.set_data(q, I, 0.03*I, f'f{k}', filepath='')
    cfg = p._build_config()
    m = (q >= cfg.q_min) & (q <= cfg.q_max)       # same mask the panel/engine apply
    lost_lo += (not m[0]); lost_hi += (not m[-1])
    if ex is None and not m.all(): ex = (repr(q[0]), repr(cfg.q_min), repr(q[-1]), repr(cfg.q_max), int(m.sum()))
print(f'Modeling, default cursors on freshly loaded data, {N} random Q grids: first point excluded {lost_lo}x, last point excluded {lost_hi}x')
print('example', ex)
