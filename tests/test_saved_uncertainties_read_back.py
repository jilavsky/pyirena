"""Saved Monte Carlo uncertainties are read back (year-end review finding 41).

The Unified background uncertainty and every Modeling parameter uncertainty
were written to the file and no loader returned them, so the Tabulate column
``UF_background_err``, the API fields and the ASCII header were always empty.
"""

import h5py
import numpy as np
import pytest

from pyirena.io.nxcansas_unified import (
    create_nxcansas_file,
    load_unified_fit_results,
    save_unified_fit_results,
)


@pytest.fixture
def nx_file(tmp_path):
    q = np.logspace(-3, -0.5, 120)
    intensity = 100.0 * np.exp(-q**2 * 50.0**2 / 3.0) + 0.01
    path = tmp_path / "sample.h5"
    create_nxcansas_file(path, q, intensity, error=0.02 * intensity,
                         sample_name="sample")
    return path, q, intensity


# ---------------------------------------------------------------------------
# Unified
# ---------------------------------------------------------------------------

def _save_unified(path, q, intensity, uncertainties):
    levels = [{"G": 100.0, "Rg": 50.0, "B": 1e-4, "P": 4.0,
               "ETA": 0.0, "PACK": 0.0, "RgCutoff": 0.0}]
    save_unified_fit_results(
        path, q, intensity, intensity, np.zeros_like(q), levels,
        background=0.01, chi_squared=1.0, num_levels=1,
        error=0.02 * intensity, uncertainties=uncertainties)


UNC = {"background": 2.5e-4,
       "levels": [{"G": 3.0, "Rg": 0.7, "B": 0.0, "P": 0.05,
                   "ETA": 0.0, "PACK": 0.0}]}


def test_unified_background_err_read_back(nx_file):
    path, q, intensity = nx_file
    _save_unified(path, q, intensity, UNC)
    res = load_unified_fit_results(path)
    assert res["background_err"] == pytest.approx(2.5e-4)
    assert res["levels"][0]["Rg_err"] == pytest.approx(0.7)


def test_unified_without_mc_loads_none(nx_file):
    path, q, intensity = nx_file
    _save_unified(path, q, intensity, None)
    assert load_unified_fit_results(path)["background_err"] is None


def test_unified_background_err_reaches_api_and_ascii(nx_file):
    from pyirena.api.results import read_unified_fit
    from pyirena.io.ascii_export import _hdr_unif
    from pyirena.io.results import load_result

    path, q, intensity = nx_file
    _save_unified(path, q, intensity, UNC)
    assert read_unified_fit(str(path))["background_err"] == pytest.approx(2.5e-4)
    assert load_result(path, "unified_fit")["background_err"] == pytest.approx(2.5e-4)
    header = "\n".join(_hdr_unif(load_unified_fit_results(path)))
    assert "Background 1/cm = " in header and "+/-" in header.split("\n")[1]


# ---------------------------------------------------------------------------
# Modeling
# ---------------------------------------------------------------------------

def _modeling_result():
    """A real ModelingResult (nothing fitted, so fit() only evaluates)."""
    from pyirena.core.modeling import ModelingConfig, ModelingEngine, SizeDistPopulation

    q = np.logspace(np.log10(0.005), np.log10(0.35), 80)
    pop = SizeDistPopulation()
    pop.enabled = True
    pop.dist_type = "gauss"
    pop.dist_params = {"mean_size": 80.0, "width": 8.0}
    pop.dist_params_fit = {"mean_size": False, "width": False}
    pop.form_factor = "sphere"
    pop.scale = 0.01
    pop.fit_scale = False
    pop.contrast = 1.0
    pop.fit_contrast = False
    cfg = ModelingConfig(populations=[pop], background=0.0,
                         fit_background=False, q_min=q.min(), q_max=q.max())
    eng = ModelingEngine()
    I = eng.total_intensity(cfg, q, use_cache=False)[0]
    return eng.fit(cfg, q, I, 0.02 * I + 1e-7)


MOD_STD = {"background": 1e-5, "pop1_dist_mean_size": 1.5,
           "pop1_dist_width": 0.4, "pop1_scale_scale": 2e-4}


def _save_modeling(path, params_std):
    from pyirena.io.nxcansas_modeling import save_modeling_results

    res = _modeling_result()
    res.params_std = dict(params_std)
    save_modeling_results(path, res)


def test_modeling_mc_uncertainties_read_back(nx_file):
    from pyirena.io.nxcansas_modeling import load_modeling_results

    path = nx_file[0]
    _save_modeling(path, MOD_STD)
    res = load_modeling_results(path)
    assert res["background_err"] == pytest.approx(1e-5)
    assert res["params_std"] == pytest.approx(MOD_STD)
    unc = res["populations"][0]["uncertainties"]
    assert unc == pytest.approx({"dist_mean_size": 1.5, "dist_width": 0.4,
                                 "scale": 2e-4})


def test_modeling_without_mc_loads_empty(nx_file):
    from pyirena.io.nxcansas_modeling import load_modeling_results

    path = nx_file[0]
    _save_modeling(path, {})
    res = load_modeling_results(path)
    assert res["background_err"] is None
    assert res["params_std"] == {}
    assert res["populations"][0]["uncertainties"] == {}


def test_modeling_old_file_without_err_datasets(nx_file):
    """A file written before (or without) MC loads with nothing, no error."""
    from pyirena.io.nxcansas_modeling import load_modeling_results

    path = nx_file[0]
    _save_modeling(path, MOD_STD)
    with h5py.File(path, "a") as f:
        grp = f["entry/modeling_results"]
        del grp["background_err"]
        for name in list(grp["pop_01"]):
            if name.endswith("_err"):
                del grp["pop_01"][name]
    res = load_modeling_results(path)
    assert res["background_err"] is None
    assert res["params_std"] == {}
    assert res["populations"][0]["uncertainties"] == {}


def test_modeling_uncertainties_reach_api(nx_file):
    from pyirena.api.results import read_modeling

    path = nx_file[0]
    _save_modeling(path, MOD_STD)
    out = read_modeling(str(path))
    assert out["background_err"] == pytest.approx(1e-5)
    assert out["populations"][0]["uncertainties"]["dist_mean_size"] == pytest.approx(1.5)


@pytest.mark.parametrize("group, name, key", [
    ("dist", "mean_size", "dist_mean_size"),
    ("ff", "aspect_ratio", "ff_aspect_ratio"),
    ("sfp", "eta", "sf_eta"),
    ("scale", "scale", "scale"),
    ("contrast", "contrast", "contrast"),
    ("uf", "Rg", "Rg"),
    ("gp", "Rg1", "Rg1"),
    ("peak", "position", "position"),
])
def test_modeling_uncertainty_keys(group, name, key):
    from pyirena.io.nxcansas_modeling import _MC_ERR_NAME, _mc_param_key

    m = _MC_ERR_NAME.match(f"pop3_{group}_{name}_err")
    assert m is not None
    assert _mc_param_key(m["group"], m["name"]) == key
