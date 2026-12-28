"""A saved Unified fit reports the statistics of the fit that was run.

Before, the writer recomputed ``fit_quality`` from every stored point and
counted every numeric level entry (fixed ones and derived invariants too) as
a free parameter: a 4-parameter fit over 100 points was saved with 8
parameters and a different reduced χ². Batch and GUI also stored residuals
divided by I when the data had no uncertainties, although the fit used unit
weights.
"""
from __future__ import annotations

import json

import h5py
import numpy as np
import pytest

import pyirena.api.control as ctrl
from pyirena.api.control.session import get_session
from pyirena.io.nxcansas_fit_quality import read_fit_quality
from pyirena.io.nxcansas_unified import create_nxcansas_file

Q = np.geomspace(0.001, 0.2, 100)
_rng = np.random.default_rng(7)
I_TRUE = 10 * np.exp(-(40 * Q) ** 2 / 3) + 1e-6 * Q ** -4 * 0 + 0.1
I_NOISY = I_TRUE * (1 + 0.03 * _rng.standard_normal(Q.size))
Q_MIN, Q_MAX = 0.002, 0.1


def _file(tmp_path, name="s.h5", error="5%"):
    path = tmp_path / name
    err = None if error is None else 0.05 * I_NOISY
    if isinstance(error, np.ndarray):
        err = error
    create_nxcansas_file(path, Q, I_NOISY, error=err, sample_name="s")
    return path


def _quality(path):
    with h5py.File(path, "r") as f:
        g = f["entry/unified_fit_results"]
        return (read_fit_quality(g),
                dict(g.attrs), g["residuals"][()], float(g["chi_squared"][()]))


def _control_fit(path, fix_background=False):
    sid = ctrl.open_dataset(str(path))["session_id"]
    assert "error" not in ctrl.select_model(sid, "unified_fit")
    assert "error" not in ctrl.add_unified_level(sid)
    if fix_background:
        assert "error" not in ctrl.fix_parameter(sid, "background")
    assert "error" not in ctrl.set_fit_q_range(sid, Q_MIN, Q_MAX)
    assert "error" not in ctrl.run_fit(sid)
    return sid


@pytest.mark.parametrize("fix_background", [False, True])
def test_control_save_matches_live_fit(tmp_path, fix_background):
    src = _file(tmp_path)
    sid = _control_fit(src, fix_background)
    model = get_session(sid).model
    n_fit = int(np.sum((Q >= Q_MIN) & (Q <= Q_MAX)))
    assert model.q_data.size == n_fit
    out = tmp_path / "saved.h5"
    assert "error" not in ctrl.save_fit(sid, output_path=str(out))

    fq, attrs, _, chi2 = _quality(out)
    assert int(fq["n_params"]) == model.n_fit_params
    assert int(fq["n_valid"]) == n_fit
    assert int(fq["dof"]) == n_fit - model.n_fit_params
    assert float(fq["reduced_chi2"]) == pytest.approx(model.reduced_chi_squared, rel=1e-9)
    assert chi2 == pytest.approx(model.chi_squared, rel=1e-9)
    assert attrs["fit_q_min"] == pytest.approx(model.q_data.min())
    assert attrs["fit_q_max"] == pytest.approx(model.q_data.max())


def _batch_fit(tmp_path, path):
    from pyirena.batch.unified import fit_unified
    from pyirena.core.unified import UnifiedFitModel

    m = UnifiedFitModel(num_levels=1)
    m.levels[0].G, m.levels[0].Rg, m.levels[0].B, m.levels[0].P = 10.0, 60.0, 1e-5, 4.0
    m.background = 0.1
    section = m.to_dict()
    section["cursor_left"], section["cursor_right"] = Q_MIN, Q_MAX
    cfg = tmp_path / "cfg.json"
    cfg.write_text(json.dumps({"_pyirena_config": {"tool": "unified_fit"},
                               "unified_fit": section}), encoding="utf-8")
    res = fit_unified(str(path), str(cfg), save_to_nexus=True)
    assert res is not None and res["success"], res and res["message"]
    return res


def test_batch_save_matches_its_own_fit(tmp_path):
    src = _file(tmp_path)
    res = _batch_fit(tmp_path, src)
    model = res["model"]
    fq, attrs, _, _ = _quality(res["output_file"])
    assert int(fq["n_params"]) == model.n_fit_params
    assert int(fq["n_valid"]) == model.q_data.size
    assert float(fq["reduced_chi2"]) == pytest.approx(
        res["parameters"]["reduced_chi_squared"], rel=1e-9)
    assert attrs["fit_q_min"] >= Q_MIN and attrs["fit_q_max"] <= Q_MAX


def test_batch_without_uncertainties_stores_unweighted_residuals(tmp_path):
    src = _file(tmp_path, error=None)
    res = _batch_fit(tmp_path, src)
    model = res["model"]
    _, attrs, resid, chi2 = _quality(res["output_file"])
    in_fit = (Q >= attrs["fit_q_min"]) & (Q <= attrs["fit_q_max"])
    # Unit weights: χ² is the plain sum of squared differences, and so is
    # the stored residual over the fitted points (it used to be divided by I).
    assert np.sum(resid[in_fit] ** 2) == pytest.approx(chi2, rel=1e-6)
    assert chi2 == pytest.approx(model.chi_squared, rel=1e-9)


def test_batch_repaired_sigma_is_used_for_residuals(tmp_path):
    err = 0.05 * I_NOISY
    err[30] = 0.0                       # repaired to error_fraction × |I|
    src = _file(tmp_path, error=err)
    res = _batch_fit(tmp_path, src)
    _, attrs, resid, chi2 = _quality(res["output_file"])
    assert np.all(np.isfinite(resid))
    in_fit = (Q >= attrs["fit_q_min"]) & (Q <= attrs["fit_q_max"])
    assert np.sum(resid[in_fit] ** 2) == pytest.approx(chi2, rel=1e-6)
