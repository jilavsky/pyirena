import os, sys, tempfile, time
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np
from pyirena.gui._qt import QApplication, QMessageBox
QMessageBox.warning = staticmethod(lambda *a, **k: QMessageBox.StandardButton.Yes)
app = QApplication.instance() or QApplication([])
from pyirena.gui.saxs_morph_panel import SaxsMorphPanel
p = SaxsMorphPanel()
q = np.logspace(-2.5, -0.3, 300); I = 1e3/(1+(q*80)**4)+0.01
p.set_data(q, I, 0.03*I, 'synt')
c = p.render_size_combo; c.setCurrentIndex(c.count()-1); print('voxels', c.currentData(), flush=True)
p.graph.set_q_range(0.03, 0.4)
p._on_calculate()
print('calc running', p._calc_worker.isRunning(), flush=True)
t0=time.time(); p.close(); print('close returned after %.1fs, worker still running: %s' % (time.time()-t0, p._calc_worker.isRunning()), flush=True)
from pyirena.gui._qt import QEvent
app.sendPostedEvents(None, QEvent.Type.DeferredDelete.value if hasattr(QEvent.Type.DeferredDelete,'value') else 52)
app.processEvents()
print('survived deferred delete', flush=True)
