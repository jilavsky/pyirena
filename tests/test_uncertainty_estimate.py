"""Uncertainties estimated from the data (core/uncertainty_estimate.py, 1.5.0).

The estimator replaces the old "σ = 5 % of I" for data without
uncertainties. These tests pin its accuracy on synthetic curves with known
σ, its diagnostics, and that every entry point (text import, NXcanSAS
without Idev, prepare_fit_arrays, Sizes) uses it and records how.
Background and numbers: planning/sigma-estimate/README.md.
"""

from pathlib import Path

import h5py
import numpy as np
import pytest

from pyirena.core.uncertainty_estimate import (
    MIN_POINTS,
    estimate_uncertainty,
    info_from_attrs,
)

Q = np.geomspace(1e-3, 0.3, 300)
BG = 0.5


def _curve(q=Q):
    """Guinier knee + Porod tail + flat background: a typical SAXS shape."""
    rg = 150.0
    return 1e4 * np.exp(-(q * rg) ** 2 / 3) + 2e-4 * q ** -4 * (1 - np.exp(-(q * rg) ** 2 / 3)) ** 3


def _noisy(sigma, seed, q=Q, base=None):
    rng = np.random.default_rng(seed)
    base = _curve(q) + BG if base is None else base
    return base + sigma * rng.standard_normal(q.size)


def _median_ratio(est, sigma):
    return float(np.median(est.sigma / sigma))


# ── Accuracy and method choice ───────────────────────────────────────────────

@pytest.mark.parametrize("seed", range(4))
def test_relative_noise_recovered(seed):
    sigma = 0.02 * (_curve() + BG)
    est = estimate_uncertainty(Q, _noisy(sigma, seed))
    assert est.source == "estimated"
    assert est.method == "noise_model"
    assert not est.correlated
    assert 0.85 < _median_ratio(est, sigma) < 1.15
    # The χ² this σ gives, relative to the true one, is what Sizes stops on.
    assert 0.75 < np.mean((sigma / est.sigma) ** 2) < 1.3


@pytest.mark.parametrize("seed", range(4))
def test_counting_noise_recovered(seed):
    I0 = _curve() + BG
    sigma = np.sqrt(9e-6 * I0.max() * I0)          # 0.3 % at the top, ~4 % at bg
    est = estimate_uncertainty(Q, _noisy(sigma, seed))
    assert est.method == "noise_model"
    assert 0.85 < _median_ratio(est, sigma) < 1.15


def test_background_subtracted_negative_points():
    I0 = _curve() + BG
    sigma = np.sqrt(9e-6 * I0.max() * I0)
    I_sub = _noisy(sigma, 3) - BG                    # high-Q points go negative
    assert np.any(I_sub < 0)
    est = estimate_uncertainty(Q, I_sub)
    assert np.all(np.isfinite(est.sigma)) and np.all(est.sigma > 0)
    assert 0.8 < _median_ratio(est, sigma) < 1.25


def test_noise_step_uses_local_estimate():
    """Noise that jumps (amplifier gain change) is not one smooth model."""
    I0 = _curve() + BG
    sigma = np.sqrt(9e-6 * I0.max() * I0)
    sigma = np.where(Q > 0.02, 4 * sigma, sigma)
    est = estimate_uncertainty(Q, _noisy(sigma, 5))
    assert est.method == "local"
    assert est.coefficients is None
    assert 0.8 < _median_ratio(est, sigma) < 1.3


def test_correlated_noise_flagged():
    rng = np.random.default_rng(7)
    w = rng.standard_normal(Q.size + 2)
    corr = (0.25 * w[:-2] + 0.5 * w[1:-1] + 0.25 * w[2:]) / np.sqrt(0.375)
    sigma = 0.02 * (_curve() + BG)
    est = estimate_uncertainty(Q, _curve() + BG + sigma * corr)
    assert est.correlated
    assert est.lag1 > -0.3
    assert est.warnings and "correlated" in est.warnings[0]
    assert "CORRELATED" in est.note()


@pytest.mark.parametrize("seed", range(6))
def test_white_noise_not_flagged(seed):
    sigma = 0.02 * (_curve() + BG)
    assert not estimate_uncertainty(Q, _noisy(sigma, 100 + seed)).correlated


# ── Fallbacks, ordering, bad points ──────────────────────────────────────────

def test_short_curve_falls_back_to_fraction():
    q = Q[:: Q.size // (MIN_POINTS - 2)][: MIN_POINTS - 1]
    I = _curve(q) + BG
    est = estimate_uncertainty(q, I, fallback_fraction=0.07)
    assert est.source == "fraction" and est.method == "fraction"
    assert np.allclose(est.sigma, 0.07 * I)
    assert "usable points" in est.warnings[0]
    assert est.attrs()["uncertainty_fraction"] == pytest.approx(0.07)


def test_order_does_not_matter():
    sigma = 0.02 * (_curve() + BG)
    I = _noisy(sigma, 11)
    order = np.random.default_rng(0).permutation(Q.size)
    a = estimate_uncertainty(Q, I)
    b = estimate_uncertainty(Q[order], I[order])
    assert np.allclose(a.sigma[order], b.sigma)


def test_unusable_points_get_nan():
    sigma = 0.02 * (_curve() + BG)
    I = _noisy(sigma, 12)
    q = Q.copy()
    I[10] = np.nan
    q[20] = -1.0
    est = estimate_uncertainty(q, I)
    assert np.isnan(est.sigma[10]) and np.isnan(est.sigma[20])
    assert np.all(np.isfinite(np.delete(est.sigma, [10, 20])))
    assert est.n_points == Q.size - 2


def test_noise_free_curve_falls_back_to_fraction():
    est = estimate_uncertainty(Q, _curve() + BG, fallback_fraction=0.05)
    assert est.source == "fraction"
    assert "no measurable random noise" in est.warnings[0]
    assert np.allclose(est.sigma, 0.05 * (_curve() + BG))


def test_length_mismatch_raises():
    with pytest.raises(ValueError):
        estimate_uncertainty(Q, Q[:-1])


# ── Provenance ───────────────────────────────────────────────────────────────

def test_attrs_round_trip_through_hdf5(tmp_path):
    est = estimate_uncertainty(Q, _noisy(0.02 * (_curve() + BG), 13))
    path = tmp_path / "a.h5"
    with h5py.File(path, "w") as f:
        ds = f.create_dataset("Idev", data=est.sigma)
        for k, v in est.attrs().items():
            ds.attrs[k] = v
    with h5py.File(path, "r") as f:
        info = info_from_attrs(f["Idev"].attrs)
    assert info["source"] == "estimated"
    assert info["method"] == est.method
    assert info["version"] == est.version
    assert info["note"] == est.note()
    assert info["coefficients"] == pytest.approx(list(est.coefficients))
    assert info_from_attrs({}) is None


def test_as_fraction_keeps_diagnostics():
    est = estimate_uncertainty(Q, _noisy(0.02 * (_curve() + BG), 14))
    I = _curve() + BG
    frac = est.as_fraction(I, "chosen")
    assert frac.source == "fraction"
    assert np.allclose(frac.sigma, 0.05 * I)
    assert frac.lag1 == est.lag1 and frac.warnings[0] == "chosen"


# ── Entry points ─────────────────────────────────────────────────────────────

def _write_two_column(path: Path, q, I):
    np.savetxt(path, np.column_stack([q, I]))
    return path


def test_text_import_estimates_and_records(tmp_path):
    from pyirena.io.hdf5 import readGenericNXcanSAS
    from pyirena.io.text_import import ensure_nxcansas_sibling

    sigma = 0.02 * (_curve() + BG)
    src = _write_two_column(tmp_path / "two.dat", Q, _noisy(sigma, 15))
    h5 = ensure_nxcansas_sibling(src)
    with h5py.File(h5, "r") as f:
        assert f.attrs["pyirena_uncertainty_source"] == "estimated"
        idev = [o for n, o in _datasets(f) if n.endswith("sasdata/Idev")][0]
        assert idev.attrs["uncertainty_source"] == "estimated"
        assert "point-to-point" in idev.attrs["uncertainty_note"]
        notes = f["entry"]["notes"]["source_conversion_notes"][()].decode()
        assert "point-to-point" in notes
    data = readGenericNXcanSAS(str(h5.parent), h5.name)
    assert data["uncertainty"]["source"] == "estimated"
    assert data["error_generated"] is False      # the file now carries Idev
    assert 0.85 < np.median(data["Error"] / (0.02 * data["Intensity"])) < 1.15


def test_text_import_three_columns_marked_file(tmp_path):
    from pyirena.io.text_import import ensure_nxcansas_sibling

    I = _curve() + BG
    src = tmp_path / "three.dat"
    np.savetxt(src, np.column_stack([Q, I, 0.03 * I]))
    h5 = ensure_nxcansas_sibling(src)
    with h5py.File(h5, "r") as f:
        assert f.attrs["pyirena_uncertainty_source"] == "file"
        idev = [o for n, o in _datasets(f) if n.endswith("sasdata/Idev")][0]
        assert np.allclose(idev[()], 0.03 * I)
        assert idev.attrs["uncertainty_source"] == "file"


def _correlated_curve(seed=16):
    rng = np.random.default_rng(seed)
    w = rng.standard_normal(Q.size + 2)
    corr = (0.25 * w[:-2] + 0.5 * w[1:-1] + 0.25 * w[2:]) / np.sqrt(0.375)
    return _curve() + BG + 0.02 * (_curve() + BG) * corr


def test_correlated_policy_fraction_and_callback(tmp_path):
    from pyirena.io.text_import import ensure_nxcansas_sibling

    src = _write_two_column(tmp_path / "corr.dat", Q, _correlated_curve())
    h5 = ensure_nxcansas_sibling(src, correlated_noise="fraction", error_fraction=0.04)
    with h5py.File(h5, "r") as f:
        idev = [o for n, o in _datasets(f) if n.endswith("sasdata/Idev")][0]
        assert idev.attrs["uncertainty_source"] == "fraction"
        assert idev.attrs["noise_correlated"]
        assert "by choice" in idev.attrs["uncertainty_warnings"]

    calls = []
    src2 = _write_two_column(tmp_path / "corr2.dat", Q, _correlated_curve(17))
    h5b = ensure_nxcansas_sibling(
        src2, correlated_noise="ask",
        on_correlated_noise=lambda est, name: calls.append(name) or "estimate")
    assert calls == ["corr2.dat"]
    with h5py.File(h5b, "r") as f:
        idev = [o for n, o in _datasets(f) if n.endswith("sasdata/Idev")][0]
        assert idev.attrs["uncertainty_source"] == "estimated"
        assert idev.attrs["noise_correlated"]


def test_pre_150_fraction_sibling_is_reconverted(tmp_path):
    from pyirena.io.text_import import ensure_nxcansas_sibling

    src = _write_two_column(tmp_path / "old.dat", Q, _noisy(0.02 * (_curve() + BG), 18))
    h5 = ensure_nxcansas_sibling(src)
    # Make it look like a 1.4 conversion: σ = 5 % of I, no source attribute.
    with h5py.File(h5, "a") as f:
        del f.attrs["pyirena_uncertainty_source"]
        idev = [o for n, o in _datasets(f) if n.endswith("sasdata/Idev")][0]
        idev[...] = 0.05 * np.abs(idev[()] * 0 + 1)
    h5 = ensure_nxcansas_sibling(src)
    with h5py.File(h5, "r") as f:
        assert f.attrs["pyirena_uncertainty_source"] == "estimated"


def test_nxcansas_without_idev_gets_estimate(tmp_path):
    from pyirena.io.hdf5 import readGenericNXcanSAS
    from pyirena.io.nxcansas_unified import create_nxcansas_file

    sigma = 0.02 * (_curve() + BG)
    create_nxcansas_file(tmp_path / "noidev.h5", Q, _noisy(sigma, 19), error=None)
    data = readGenericNXcanSAS(str(tmp_path), "noidev.h5")
    assert data["error_generated"] is True
    assert data["uncertainty"]["source"] == "estimated"
    assert data["Error_Attributes"]["uncertainty_source"] == "estimated"
    assert 0.85 < np.median(data["Error"] / sigma) < 1.15


def test_prepare_fit_arrays_estimates_missing_sigma():
    from pyirena.core.fit_data import prepare_fit_arrays, q_range_mask

    sigma = 0.02 * (_curve() + BG)
    I = _noisy(sigma, 20)
    fit = prepare_fit_arrays(Q, I, None, base_mask=q_range_mask(Q, 0.01, 0.1))
    assert fit.error is not None
    assert fit.uncertainty["source"] == "estimated"
    assert any("no uncertainties" in n for n in fit.notes())
    # Estimated on the whole curve, then cut to the Q range.
    full = estimate_uncertainty(Q, I).sigma
    assert np.allclose(fit.error, full[fit.index])


# ── Size Distribution ────────────────────────────────────────────────────────

def test_sizes_uncertainty_mode_config_round_trip():
    from pyirena.core.sizes import SizesDistribution

    s = SizesDistribution()
    assert s.uncertainty_mode == "data" and not s.fractional_error
    s.fractional_error = True
    assert s.uncertainty_mode == "fraction"
    s.uncertainty_mode = "estimate"
    s.fractional_error = False              # leaves 'estimate' alone
    assert s.uncertainty_mode == "estimate"
    d = s.to_dict()
    assert d["uncertainty_mode"] == "estimate" and d["fractional_error"] is False
    assert SizesDistribution.from_dict(d).uncertainty_mode == "estimate"
    # Pre-1.5.0 configs carry only the switch.
    assert SizesDistribution.from_dict({"fractional_error": True}).uncertainty_mode == "fraction"
    assert SizesDistribution.from_dict({"fractional_error": False}).uncertainty_mode == "data"
    # The new key wins whatever the order.
    both = {"uncertainty_mode": "estimate", "fractional_error": True}
    assert SizesDistribution.from_dict(both).uncertainty_mode == "estimate"


def test_sizes_tool_config_reads_both_dialects():
    from pyirena.core.tool_config import build_setup

    old = build_setup({"fractional_error": True}, "sizes").model
    new = build_setup({"uncertainty_mode": "estimate", "fractional_error": False},
                      "sizes").model
    assert old.uncertainty_mode == "fraction"
    assert new.uncertainty_mode == "estimate"


def _sphere_data(seed=21):
    from pyirena.core.form_factors import build_g_matrix
    from pyirena.core.sizes import make_r_grid

    q = np.geomspace(3e-3, 0.3, 200)
    r = make_r_grid(20, 800, 60, True)
    p = np.exp(-(np.log(r) - np.log(150)) ** 2 / (2 * 0.3 ** 2))
    p *= 0.01 / np.trapezoid(p, r)
    G = build_g_matrix(q, r, "sphere", 100.0)
    I0 = G @ (p * np.gradient(r)) + 0.1
    sigma = 0.02 * I0
    return q, I0 + sigma * np.random.default_rng(seed).standard_normal(q.size), sigma


def test_sizes_estimate_mode_records_source():
    from pyirena.core.sizes import SizesDistribution

    q, I, sigma = _sphere_data()
    s = SizesDistribution()
    s.r_min, s.r_max, s.n_bins, s.contrast, s.background = 20, 800, 60, 100.0, 0.1
    s.uncertainty_mode = "estimate"
    res = s.fit(q, I, sigma * 1000)            # the data's σ is ignored
    assert res["success"]
    assert res["uncertainty_source"] == "estimated"
    assert 0.8 < np.median(res["err"] / sigma[: len(res["err"])]) < 1.25
    rec = s.uncertainty_record(res)
    assert rec["uncertainty_mode"] == "estimate"
    assert rec["uncertainty_source"] == "estimated"
    assert "point-to-point" in rec["uncertainty_note"]

    s.uncertainty_mode = "data"
    assert s.fit(q, I, sigma)["uncertainty_source"] == "data"
    assert s.fit(q, I, None)["uncertainty_source"] == "estimated"


def test_sizes_mc_reuses_main_estimate(monkeypatch):
    """Refits weight by the main fit's estimate, not a re-estimate."""
    import pyirena.core.uncertainty_estimate as ue
    from pyirena.core.sizes import SizesDistribution

    q, I, _ = _sphere_data(22)
    s = SizesDistribution()
    s.r_min, s.r_max, s.n_bins, s.contrast, s.background = 20, 800, 40, 100.0, 0.1
    s.uncertainty_mode = "estimate"
    calls = []
    real = ue.estimate_uncertainty
    monkeypatch.setattr(ue, "estimate_uncertainty",
                        lambda *a, **k: calls.append(1) or real(*a, **k))
    mc = s.calculate_uncertainty_mc(q, I, None, n_runs=3, seed=1)
    assert mc["sigma_source"] == "estimated"
    assert len(calls) == 1


def test_state_migration_sizes_v5_to_v6(tmp_path):
    import json

    from pyirena.state.state_manager import StateManager

    path = tmp_path / "state.json"
    path.write_text(json.dumps({"sizes": {"schema_version": 5, "fractional_error": True}}),
                    encoding="utf-8")
    sm = StateManager(state_file=path)
    assert sm.get("sizes", "uncertainty_mode") == "fraction"
    assert sm.get("sizes", "schema_version") == 6
    assert sm.get("data_selector", "correlated_noise") == "ask"


def test_api_set_error_handling_mode():
    from pyirena.api.control import sizes as ctl
    from pyirena.api.control.data_session import close_session, open_dataset_from_data

    q, I, sigma = _sphere_data(23)
    sid = open_dataset_from_data(q.tolist(), I.tolist(), sigma.tolist())["session_id"]
    try:
        assert "error" not in ctl.select_sizes_model(sid, "regularization")
        out = ctl.set_error_handling(sid, uncertainty_mode="estimate")
        assert out["config"]["uncertainty_mode"] == "estimate"
        assert out["config"]["fractional_error"] is False
        out = ctl.set_error_handling(sid, fractional_error=True)
        assert out["config"]["uncertainty_mode"] == "fraction"
        assert ctl.set_error_handling(sid, uncertainty_mode="guess")["code"] == "BAD_VALUE"
    finally:
        close_session(sid)


def _datasets(f):
    out = []
    f.visititems(lambda n, o: out.append((n, o)) if isinstance(o, h5py.Dataset) else None)
    return out
