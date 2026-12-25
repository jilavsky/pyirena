import os, sys, shutil, tempfile, json
os.environ['QT_QPA_PLATFORM']='offscreen'
os.environ['PYIRENA_STATE_DIR']=tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/state')
import numpy as np, h5py
from pyirena.gui._qt import QApplication, QMessageBox
app = QApplication.instance() or QApplication([])
from pyirena.gui.waxs_peakfit_panel import WAXSPeakFitPanel
from pyirena.core.waxs_peakfit import default_peak_params
from pyirena.io.nxcansas_waxs_peakfit import load_waxs_peakfit_results
D='/tmp/pyirena_review/gui_fit/data/'
w = tempfile.mkdtemp(dir='/tmp/pyirena_review/gui_fit/data')
A = shutil.copy(D+'test1.h5', w)
rng = np.random.default_rng(1)
q = np.linspace(1.0, 4.0, 1500)
g = lambda q0, a, fw: a*np.exp(-4*np.log(2)*(q-q0)**2/fw**2)
I0 = 50 + g(3.0, 2000, 0.03) + g(2.0, 400, 0.05) + g(1.3, 500, 0.04)   # third peak outside the fit range
dI = np.sqrt(I0); I = I0 + rng.normal(0, dI)
p = WAXSPeakFitPanel()
p.set_data(q, I, dI, label='synt', filepath=A, is_nxcansas=False)
p._ps_crosscorr_cb.setChecked(False); p._ps_scan_cb.setChecked(False)
p._clear_peaks()
p._add_peak_row(default_peak_params('Gaussian', Q0=3.0, A=1500, FWHM=0.03))   # strong peak first
p._add_peak_row(default_peak_params('Gaussian', Q0=2.0, A=350, FWHM=0.05))    # weak peak second
p._graph.set_q_range(1.6, 3.6)
p._run_fit(); p._jobs.wait()
r = p._last_fit_result
print('bg', p._bg_combo.currentText()); print('status:', p._status.text())
print('fit: red chi2', r['reduced_chi2'], 'chi2', r.get('chi2'), 'dof', r.get('dof'))
for pk, sd in zip(r['peaks'], r['peaks_std']): print('  fit peak Q0', pk['Q0']['value'], 'A', pk['A']['value'], 'A_std', sd.get('A'), 'Q0_std', sd.get('Q0'))
p._sort_peaks_by_q()
print('store', p._store_in_file())
s = load_waxs_peakfit_results(A)
print('stored: red chi2', s.get('reduced_chi2', s.get('reduced_chi_squared')), 'chi2', s.get('chi2', s.get('chi_squared')), 'dof', s.get('dof'))
for pk, sd in zip(s['peaks'], s.get('peaks_std', [])): print('  stored peak Q0', pk['Q0']['value'], 'A', pk['A']['value'], 'A_std', sd.get('A'), 'Q0_std', sd.get('Q0'))
from pyirena.core.waxs_peakfit import compute_adaptive_background
bgp = p._get_bg_params(); print('bg params', bgp)
m = (q>=1.6)&(q<=3.6)
b_full = compute_adaptive_background(q, I, 'SNIP', bgp)[m]
b_crop = compute_adaptive_background(q[m], I[m], 'SNIP', bgp)
print('SNIP bg full-vs-cropped inside fit range: max abs diff', np.max(np.abs(b_full-b_crop)), 'median bg', np.median(b_crop), 'max rel', np.max(np.abs(b_full/b_crop-1)))
print('fit I_bg present', 'I_bg' in r, None if 'I_bg' not in r else (np.median(r['I_bg']), np.max(np.abs(np.asarray(r['I_bg'])-b_crop))))
Im = np.asarray(r['I_model']); res = (I[m]-Im)/dI[m]
print('recomputed red chi2 from fit I_model', np.sum(res**2)/994, 'len', len(Im), m.sum())
