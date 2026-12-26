"""Batch and ``analyze`` read one configuration the same way.

Year-end review 2026, finding 49:

* an ``export_results()`` reply saved as JSON was accepted by ``analyze`` and
  refused by ``fit_unified`` — batch had a second gatekeeper (a
  ``_pyirena_config`` header check) ahead of the shared reader;
* ``load_slit_smeared`` reached the setup object and was never read for
  Simple Fits, which fitted the desmeared copy as pinhole where Unified,
  given the same key, loaded the smeared copy;
* ``analyze`` ignored the WAXS ``peak_find`` block batch honours, and caught
  any ``TypeError`` to rerun the fit silently with defaults.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from pyirena.io.h5open import open_h5
from pyirena.io.nxcansas_unified import create_nxcansas_file


def _unified_curve():
    from scipy.special import erf

    rng = np.random.default_rng(1)
    q = np.geomspace(0.001, 0.3, 200)
    Rg, G, P = 50.0, 100.0, 4.0
    B = G * P / Rg ** P * 1.2
    I0 = (G * np.exp(-(q * Rg) ** 2 / 3)
          + B * (erf(q * Rg / np.sqrt(6)) ** 3 / q) ** P + 0.05)
    e = 0.03 * I0
    return q, I0 + rng.normal(0, e), e


def test_export_reply_json_runs_in_batch_like_analyze(tmp_path):
    from pyirena import batch
    from pyirena.api import control as c

    q, I, e = _unified_curve()
    data = {"q": q.tolist(), "intensity": I.tolist(), "error": e.tolist()}
    opened = c.open_dataset_from_data(q=data["q"], intensity=data["intensity"],
                                      error=data["error"])
    sid = opened["session_id"]
    try:
        c.select_model(sid, "unified_fit", nlevels=1)
        c.set_parameter_value(sid, "G_1", 80.0)
        c.set_parameter_value(sid, "Rg_1", 40.0)
        c.set_parameter_value(sid, "B_1", 1e-5)
        c.set_fit_q_range(sid, 0.002, 0.2)
        assert "error" not in c.run_fit(sid)
        reply = c.export_results(sid)
    finally:
        c.close_session(sid)
    assert "_pyirena_config" not in reply      # the wrapper batch used to refuse

    a = c.analyze(data, reply)
    assert "error" not in a, a

    cfg = tmp_path / "reply.json"
    cfg.write_text(json.dumps(reply, default=float), encoding="utf-8")
    f = tmp_path / "u.h5"
    create_nxcansas_file(f, q, I, e, sample_name="u")
    r = batch.fit_unified(f, cfg)
    assert r is not None and r["success"], r
    assert r["parameters"]["chi_squared"] == pytest.approx(
        a["quality"]["chi_squared"], rel=1e-6)
    # The reply's own fit range was used, not the whole curve.
    assert len(r["data"]["Q_fit"]) == a["quality"]["n_points_fitted"]

    # fit_pyirena discovers the tool of a single-tool wrapper too.
    rp = batch.fit_pyirena(f, cfg, save_to_nexus=False)
    assert rp is not None and rp["tools_run"] == ["unified_fit"]


def test_non_config_json_is_still_refused(tmp_path):
    from pyirena import batch

    f = tmp_path / "u.h5"
    q, I, e = _unified_curve()
    create_nxcansas_file(f, q, I, e, sample_name="u")
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({"hello": 1}), encoding="utf-8")
    refused = batch.fit_simple_from_config(f, bad)
    assert refused["success"] is False and refused["stage"] == "config"
    lst = tmp_path / "list.json"
    lst.write_text("[1, 2]", encoding="utf-8")
    # A failure dict, never None (1.5.0): success, message, stage, output_file.
    refused = batch.fit_unified(f, lst)
    assert refused["success"] is False and refused["stage"] == "config"
    assert refused["output_file"] is None and refused["message"]


def _smr_file(tmp_path):
    q = np.geomspace(0.002, 0.1, 120)
    I0 = 50 * np.exp(-(q * 40.0) ** 2 / 3)
    e = 0.02 * I0 + 1e-6
    f = tmp_path / "smr.h5"
    create_nxcansas_file(f, q, I0, e, sample_name="smr")
    with open_h5(f, "r+") as h:
        name = h["entry"].attrs.get("default")
        if isinstance(name, bytes):
            name = name.decode()
        h.copy(f"entry/{name}", f"entry/{name}_SMR")
        grp = h[f"entry/{name}_SMR"]
        g = grp["sasdata"] if "sasdata" in grp else grp
        g["I"][...] = I0 * 3.0                  # the smeared copy is distinguishable
        g.create_dataset("dQl", data=0.02)
        g["Q"].attrs["resolutions"] = "dQl"
    return f


def test_simple_fits_honours_load_slit_smeared(tmp_path):
    from pyirena import batch

    f = _smr_file(tmp_path)
    cfg = tmp_path / "smr.json"
    cfg.write_text(json.dumps({"_pyirena_config": {"version": "1.3.1"},
                               "simple_fits": {"model": "Guinier",
                                               "load_slit_smeared": True}}), encoding="utf-8")
    r = batch.fit_simple_from_config(f, cfg, save_to_nexus=False)
    assert r["success"], r
    # The smeared copy (3× the desmeared one) was loaded and fitted with a
    # smeared model, so I0 comes out near 3×50, not 50.
    assert r["params"]["I0"] > 120.0

    ucfg = tmp_path / "usmr.json"
    ucfg.write_text(json.dumps({"_pyirena_config": {"version": "1.3.1"},
                                "unified_fit": {"num_levels": 1, "levels": [
                                    {"G": 100, "Rg": 40, "B": 1e-5, "P": 4,
                                     "fit_G": True, "fit_Rg": True}],
                                    "load_slit_smeared": True}}), encoding="utf-8")
    u = batch.fit_unified(f, ucfg, save_to_nexus=False)
    assert r["params"]["I0"] == pytest.approx(u["parameters"]["levels"][0]["G"], rel=1e-3)


def test_simple_fits_manual_slit_on_text_file_without_smr(tmp_path):
    """Smearing switched on at a typed-in length is not a request for _SMR data."""
    from pyirena import batch

    q = np.geomspace(0.002, 0.1, 120)
    I0 = 50 * np.exp(-(q * 40.0) ** 2 / 3)
    dat = tmp_path / "g.dat"
    np.savetxt(dat, np.c_[q, I0, 0.02 * I0 + 1e-6])
    cfg = tmp_path / "c.json"
    cfg.write_text(json.dumps({"_pyirena_config": {"version": "1.3.1"},
                               "simple_fits": {"model": "Guinier",
                                               "use_slit_smearing": True,
                                               "slit_length": 0.02,
                                               "load_slit_smeared": False}}), encoding="utf-8")
    r = batch.fit_simple_from_config(dat, cfg, save_to_nexus=False)
    assert r is not None and r["success"], r


def _waxs_curve():
    rng = np.random.default_rng(5)
    q = np.linspace(1.0, 3.0, 800)

    def g(q0, a, w):
        return a * np.exp(-0.5 * ((q - q0) / (w / 2.3548)) ** 2)

    I0 = 5 + 2 * q + g(1.5, 100, 0.03) + g(2.2, 60, 0.04)
    e = np.sqrt(I0) * 0.3
    return q, I0 + rng.normal(0, e), e


def test_analyze_honours_waxs_peak_find(tmp_path):
    from pyirena import batch
    from pyirena.api import control as c

    q, I, e = _waxs_curve()
    sec = {"bg_shape": "Linear", "peaks": [],
           "peak_find": {"prominence": 0.05, "min_fwhm": 0.005, "max_fwhm": 0.3,
                         "min_distance": 0.02},
           "q_min": 1.0, "q_max": 3.0}
    cfg = {"_pyirena_config": {"version": "1.3.1"}, "waxs_peakfit": sec}
    p = tmp_path / "w.json"
    p.write_text(json.dumps(cfg), encoding="utf-8")
    f = tmp_path / "w.h5"
    create_nxcansas_file(f, q, I, e, sample_name="w")
    b = batch.fit_waxs(f, p, save_to_nexus=False)
    assert b["success"]

    a = c.analyze({"q": q.tolist(), "intensity": I.tolist(), "error": e.tolist()}, cfg)
    assert "error" not in a, a
    assert len(a["results"]["peaks"]) == len(b["peaks"])
    assert a["quality"]["reduced_chi_squared"] == pytest.approx(b["reduced_chi2"], rel=1e-9)


def test_analyze_does_not_rerun_with_defaults_on_type_error(monkeypatch):
    from pyirena.api import control as c

    calls = []

    def broken_runner(session_id, no_limits=False):
        calls.append({"no_limits": no_limits})
        raise TypeError("something inside the fit")

    monkeypatch.setattr(c, "run_simple_fit", broken_runner)
    q, I, e = _unified_curve()
    cfg = {"_pyirena_config": {"version": "1.3.1"},
           "simple_fits": {"model": "Guinier", "no_limits": True}}
    out = c.analyze({"q": q.tolist(), "intensity": I.tolist(), "error": e.tolist()}, cfg)
    assert len(calls) == 1, "the fit must not be repeated with the runner's defaults"
    assert calls[0].get("no_limits") is True
    assert out.get("code") == "FIT_EXCEPTION"
    assert "TypeError" in out["error"]


def test_every_batch_function_reports_failure_as_a_dict(tmp_path):
    """No public batch function returns None (decided 26-12-2026)."""
    from pyirena import batch

    missing = tmp_path / "missing.h5"
    cfg = tmp_path / "cfg.json"
    cfg.write_text("[1]", encoding="utf-8")
    calls = [
        lambda: batch.fit_unified(missing, cfg),
        lambda: batch.fit_sizes(missing, cfg),
        lambda: batch.fit_modeling(missing, cfg),
        lambda: batch.fit_saxs_morph(missing, cfg),
        lambda: batch.fit_simple_from_config(missing, cfg),
        lambda: batch.fit_waxs_peaks_from_config(missing, cfg),
        lambda: batch.fit_carbon_from_config(missing, cfg),
        lambda: batch.fit_pyirena(missing, cfg),
        lambda: batch.manipulate_data(missing, "scale"),
        lambda: batch.average_data([]),
        lambda: batch.merge_data(missing, missing),
        lambda: batch.igor_to_nexus(missing),
    ]
    for call in calls:
        out = call()
        assert isinstance(out, dict), call
        assert out["success"] is False and out["message"] and out["output_file"] is None
        assert out.get("stage") in batch._common.BATCH_STAGES
