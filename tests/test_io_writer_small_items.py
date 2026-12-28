"""Small io writer items from the year-end review (finding 45).

* WAXS writer paired peaks with their uncertainties through ``zip()``, so a
  short uncertainty list silently dropped peaks.
* Unified writer skipped level values that were numpy scalars other than
  np.float64 (np.float32, np.int32, ...).
* ``print_sizes_results`` raised on any missing scalar.
* Saved Simple Fits recorded the model's default Monte Carlo count (50),
  not the count used, or 0 when no Monte Carlo ran.
"""

import numpy as np
import pytest

from pyirena.io.nxcansas_unified import (
    create_nxcansas_file,
    load_unified_fit_results,
    save_unified_fit_results,
)


@pytest.fixture
def nx_file(tmp_path):
    q = np.linspace(0.002, 0.02, 80)
    intensity = 500.0 * np.exp(-q**2 * 40.0**2 / 3.0)
    path = tmp_path / "sample.h5"
    create_nxcansas_file(path, q, intensity, error=0.01 * intensity,
                         sample_name="sample")
    return path, q, intensity


# ── WAXS ─────────────────────────────────────────────────────────────────────

def _waxs_result(peaks_std):
    peaks = [
        {"shape": "Gauss", "A": {"value": 50.0}, "Q0": {"value": 2.0},
         "FWHM": {"value": 0.05}},
        {"shape": "Lorentz", "A": {"value": 20.0}, "Q0": {"value": 3.1},
         "FWHM": {"value": 0.08}},
    ]
    res = {"peaks": peaks, "bg_shape": "Constant",
           "bg_params": {"bg0": {"value": 1.5}}, "chi2": 2.5,
           "reduced_chi2": 1.1, "dof": 290}
    if peaks_std != "missing":
        res["peaks_std"] = peaks_std
    return res


@pytest.mark.parametrize("peaks_std", ["missing", None, []])
def test_waxs_without_uncertainties_saves_every_peak(nx_file, peaks_std):
    from pyirena.io.nxcansas_waxs_peakfit import (
        load_waxs_peakfit_results,
        save_waxs_peakfit_results,
    )
    path = nx_file[0]
    q = np.linspace(1.0, 4.0, 300)
    save_waxs_peakfit_results(path, _waxs_result(peaks_std), q)
    assert len(load_waxs_peakfit_results(path)["peaks"]) == 2


def test_waxs_short_uncertainty_list_refused(nx_file):
    from pyirena.io.nxcansas_waxs_peakfit import save_waxs_peakfit_results

    path = nx_file[0]
    q = np.linspace(1.0, 4.0, 300)
    with pytest.raises(ValueError, match="2 peaks but 1"):
        save_waxs_peakfit_results(path, _waxs_result([{"Q0": 0.001}]), q)


# ── Unified numpy scalars ────────────────────────────────────────────────────

def test_unified_numpy_scalar_level_values_saved(nx_file):
    path, q, intensity = nx_file
    levels = [{"G": np.float32(500.0), "Rg": np.float32(40.0),
               "B": np.float64(1e-4), "P": np.int32(4),
               "ETA": np.int64(0), "PACK": 0.0, "RgCutoff": 0.0,
               "correlated": np.bool_(True)}]
    save_unified_fit_results(path, q, intensity, intensity, np.zeros_like(q),
                             levels, background=0.0, chi_squared=1.0,
                             num_levels=1, error=0.01 * intensity)
    lvl = load_unified_fit_results(path)["levels"][0]
    assert lvl["G"] == pytest.approx(500.0)
    assert lvl["Rg"] == pytest.approx(40.0)
    assert lvl["P"] == pytest.approx(4.0)
    assert lvl["ETA"] == 0.0
    assert lvl["correlated"] is True


# ── print_sizes_results ──────────────────────────────────────────────────────

def test_print_sizes_results_missing_scalars(capsys):
    from pyirena.io.nxcansas_sizes import print_sizes_results

    print_sizes_results({})
    print_sizes_results({"chi_squared": None, "rg": 12.0, "r_grid": np.array([])})
    out = capsys.readouterr().out
    assert "Chi-squared:     N/A" in out
    assert "12.00" in out


# ── Simple Fits Monte Carlo count ────────────────────────────────────────────

def _guinier_fit(q, intensity):
    from pyirena.core.simple_fits import SimpleFitModel

    m = SimpleFitModel()            # Guinier; n_mc_runs defaults to 50
    return m, m.fit(q, intensity, 0.01 * intensity)


def test_simple_fits_without_mc_records_zero(nx_file):
    from pyirena.io.nxcansas_simple_fits import (
        load_simple_fit_results,
        save_simple_fit_results,
    )
    path, q, intensity = nx_file
    m, result = _guinier_fit(q, intensity)
    save_simple_fit_results(path, result, model_obj=m)
    assert load_simple_fit_results(path)["n_mc_runs"] == 0


def test_simple_fits_records_runs_used(nx_file):
    from pyirena.io.nxcansas_simple_fits import (
        load_simple_fit_results,
        save_simple_fit_results,
    )
    path, q, intensity = nx_file
    m, result = _guinier_fit(q, intensity)
    result["n_mc_runs"] = 20
    save_simple_fit_results(path, result, model_obj=m)
    assert load_simple_fit_results(path)["n_mc_runs"] == 20


def test_batch_simple_fit_records_runs_used(nx_file):
    from pyirena.batch.simple import fit_simple
    from pyirena.io.nxcansas_simple_fits import load_simple_fit_results

    path = nx_file[0]
    res = fit_simple(path, {"model": "Guinier"}, with_uncertainty=True,
                     n_mc_runs=12, verbose=False)
    assert res is not None and res.get("success")
    assert load_simple_fit_results(path)["n_mc_runs"] == 12


def test_batch_simple_fit_without_mc_records_zero(nx_file):
    from pyirena.batch.simple import fit_simple
    from pyirena.io.nxcansas_simple_fits import load_simple_fit_results

    path = nx_file[0]
    res = fit_simple(path, {"model": "Guinier"}, verbose=False)
    assert res is not None and res.get("success")
    assert load_simple_fit_results(path)["n_mc_runs"] == 0


def test_gui_simple_fits_store_records_runs_used(tmp_path):
    """GUI: Fit, MC with the spin box at 7, Store -> the file says 7."""
    import os
    import time

    try:
        from pyirena.gui._qt import QApplication, QMessageBox
    except ImportError:                                  # pragma: no cover
        pytest.skip("Qt not available")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from pyirena.gui.simple_fits_panel import SimpleFitsPanel
    from pyirena.io.nxcansas_simple_fits import load_simple_fit_results

    app = QApplication.instance() or QApplication([])
    q = np.geomspace(1e-3, 0.03, 120)
    rng = np.random.default_rng(3)
    I = 1e3 * np.exp(-(q * 60) ** 2 / 3) * (1 + 0.02 * rng.standard_normal(q.size))
    path = tmp_path / "g.h5"
    create_nxcansas_file(path, q, I, error=0.03 * np.abs(I), sample_name="g")

    def wait(p):
        t0 = time.time()
        while p.series_fit_busy() and time.time() - t0 < 120:
            app.processEvents()
            time.sleep(0.01)
        app.processEvents()

    p = SimpleFitsPanel()
    orig = {fn: getattr(QMessageBox, fn) for fn in ("warning", "critical", "information")}
    for fn in orig:
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: None))
    try:
        assert p.series_load(str(path))
        p._run_fit()
        wait(p)
        if p.fit_result is None or not p.fit_result.get("success"):
            pytest.skip("Simple Fits default model did not fit")
        p.n_runs_spin.setValue(7)
        p._calculate_uncertainty()
        wait(p)
        assert p.fit_result.get("n_mc_runs") == 7
        assert p._store_results()
        assert load_simple_fit_results(path)["n_mc_runs"] == 7
    finally:
        for fn, f in orig.items():
            setattr(QMessageBox, fn, f)
        p.close()
