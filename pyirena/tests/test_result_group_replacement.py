"""A failed write or a failed fit must never cost the file its accepted result.

Result writers build the new group under a temporary name and swap it in only
when complete (``pyirena.io._group_swap.replacing_group``); batch paths write
only fits that succeeded; the Series walker treats a result whose own
``success`` flag is false as a failed file and does not Store it.
"""
from __future__ import annotations

import json

import h5py
import numpy as np
import pytest

from pyirena.io._group_swap import (
    NEW_SUFFIX,
    OLD_SUFFIX,
    recover_interrupted_swap,
    replacing_group,
)
from pyirena.io.nxcansas_unified import create_nxcansas_file, save_unified_fit_results

_Q = np.geomspace(1e-3, 0.3, 120)
_I = 10 * np.exp(-(40 * _Q) ** 2 / 3) + 0.1


@pytest.fixture
def nx_file(tmp_path):
    q, intensity = _Q, _I
    path = tmp_path / "sample.h5"
    create_nxcansas_file(path, q, intensity, error=0.05 * intensity, sample_name="sample")
    return path


def _names(path):
    with h5py.File(path, "r") as f:
        out = []
        f.visit(out.append)
    return out


def _no_leftovers(path):
    return not any(n.endswith((NEW_SUFFIX, OLD_SUFFIX)) for n in _names(path))


# ── replacing_group itself ──────────────────────────────────────────────────

class TestReplacingGroup:
    def test_successful_body_replaces_the_group(self, tmp_path):
        p = tmp_path / "a.h5"
        with h5py.File(p, "w") as f:
            f.create_group("entry/res").attrs["v"] = 1
            with replacing_group(f, "entry/res") as g:
                g.attrs["v"] = 2
            assert f["entry/res"].attrs["v"] == 2
        assert _no_leftovers(p)

    def test_failing_body_keeps_the_previous_group(self, tmp_path):
        p = tmp_path / "a.h5"
        with h5py.File(p, "w") as f:
            old = f.create_group("entry/res")
            old.attrs["v"] = 1
            old.create_dataset("x", data=[1.0, 2.0])
            with pytest.raises(ValueError):
                with replacing_group(f, "entry/res") as g:
                    g.attrs["v"] = 2
                    raise ValueError("late failure")
            assert f["entry/res"].attrs["v"] == 1
            np.testing.assert_array_equal(f["entry/res/x"][()], [1.0, 2.0])
        assert _no_leftovers(p)

    def test_creates_missing_parents(self, tmp_path):
        p = tmp_path / "a.h5"
        with h5py.File(p, "w") as f:
            with replacing_group(f, "entry/new_results") as g:
                g.attrs["v"] = 3
            assert f["entry/new_results"].attrs["v"] == 3

    def test_interrupted_between_renames_promotes_the_finished_group(self, tmp_path):
        p = tmp_path / "a.h5"
        with h5py.File(p, "w") as f:
            f.create_group("entry/res" + OLD_SUFFIX).attrs["v"] = 1
            f.create_group("entry/res" + NEW_SUFFIX).attrs["v"] = 2
            recover_interrupted_swap(f, "entry/res")
            assert f["entry/res"].attrs["v"] == 2
        assert _no_leftovers(p)

    def test_only_old_group_left_is_put_back(self, tmp_path):
        p = tmp_path / "a.h5"
        with h5py.File(p, "w") as f:
            f.create_group("entry/res" + OLD_SUFFIX).attrs["v"] = 1
            recover_interrupted_swap(f, "entry/res")
            assert f["entry/res"].attrs["v"] == 1

    def test_half_written_new_group_beside_accepted_one_is_discarded(self, tmp_path):
        p = tmp_path / "a.h5"
        with h5py.File(p, "w") as f:
            f.create_group("entry/res").attrs["v"] = 1
            f.create_group("entry/res" + NEW_SUFFIX).attrs["v"] = 99
            with replacing_group(f, "entry/res") as g:
                g.attrs["v"] = 2
            assert f["entry/res"].attrs["v"] == 2
        assert _no_leftovers(p)


# ── a real writer with a late failure ───────────────────────────────────────

def _save_unified(path, chi2, slit_length=0.0):
    q, intensity = _Q, _I
    levels = [{"G": 10.0, "Rg": 40.0, "B": 1e-9, "P": 4.0, "RgCO": 0.0,
               "ETA": 0.0, "PACK": 0.0, "K": 1.0, "correlated": False}]
    save_unified_fit_results(path, q, intensity, intensity, 0 * q, levels,
                             background=0.1, chi_squared=chi2, num_levels=1,
                             slit_length=slit_length)


def test_unified_writer_failure_keeps_previous_result(nx_file):
    _save_unified(nx_file, chi2=1.25)
    with pytest.raises((TypeError, ValueError)):
        _save_unified(nx_file, chi2=99.0, slit_length="not a number")
    with h5py.File(nx_file, "r") as f:
        g = f["entry/unified_fit_results"]
        assert float(g["chi_squared"][()]) == pytest.approx(1.25)
        assert "Q" in g and len(g.keys()) > 3
    assert _no_leftovers(nx_file)


def test_every_result_writer_uses_the_safe_replacement():
    """No writer may go back to delete-then-create."""
    import inspect
    import re

    import pyirena.io.nxcansas_carbon_fit as m1
    import pyirena.io.nxcansas_data_manipulation as m2
    import pyirena.io.nxcansas_data_merge as m3
    import pyirena.io.nxcansas_fractals as m4
    import pyirena.io.nxcansas_modeling as m5
    import pyirena.io.nxcansas_saxs_morph as m6
    import pyirena.io.nxcansas_simple_fits as m7
    import pyirena.io.nxcansas_sizes as m8
    import pyirena.io.nxcansas_unified as m9
    import pyirena.io.nxcansas_waxs_peakfit as m10

    for mod in (m1, m2, m3, m4, m5, m6, m7, m8, m9, m10):
        src = inspect.getsource(mod)
        assert "replacing_group(" in src, mod.__name__
        assert not re.search(r"del f\[(_GROUP|full_path|full|gpath|unified_path)\]", src), \
            mod.__name__


# ── batch: a fit that did not converge is not written ───────────────────────

class TestCarbonBatchKeepsAcceptedResult:
    """A starved Carbon fit must not replace the file's accepted result."""

    @pytest.fixture
    def carbon_file(self, tmp_path):
        from pyirena.core.carbon_fit import CarbonFitModel

        model = CarbonFitModel()
        model.q_min, model.q_max = 1e-3, 4.0
        q = np.logspace(-3, 0.6, 300)
        # Three times stronger than the start model plus an offset: a full
        # budget converges, one iteration per parameter does not.
        intensity = 3.0 * model.evaluate(q) + 0.5
        path = tmp_path / "carbon.h5"
        create_nxcansas_file(path, q, intensity, error=0.01 * intensity,
                             sample_name="carbon")
        return path, model

    @staticmethod
    def _cfg(tmp_path, section, name):
        cfg = tmp_path / name
        cfg.write_text(json.dumps({"_pyirena_config": {"tool": "carbon_fit"},
                                   "carbon_fit": section}), encoding="utf-8")
        return cfg

    def test_non_converged_fit_leaves_stored_result(self, carbon_file, tmp_path):
        # Without the contrast libraries the 'auto' contrasts fall back to the
        # manual values and the starved fit no longer fails, which this test
        # relies on (planning/TODO.md, Carbon contrast fallback).
        pytest.importorskip("periodictable")
        pytest.importorskip("xraydb")
        from pyirena.batch.carbon_fit import fit_carbon_from_config

        path, model = carbon_file
        good = fit_carbon_from_config(path, self._cfg(tmp_path, model.to_dict(), "good.json"),
                                      save_to_nexus=True)
        assert good["success"], good["message"]
        with h5py.File(path, "r") as f:
            before = dict(f["entry/carbon_fit_results"].attrs.items())
            chi2_before = float(f["entry/carbon_fit_results"].attrs.get(
                "chi_squared", np.nan)) if "chi_squared" in f[
                "entry/carbon_fit_results"].attrs else None

        starved = model.to_dict()
        starved["max_iterations"] = 1
        bad = fit_carbon_from_config(path, self._cfg(tmp_path, starved, "bad.json"),
                                     save_to_nexus=True)
        assert bad["success"] is False

        with h5py.File(path, "r") as f:
            g = f["entry/carbon_fit_results"]
            after = dict(g.attrs.items())
            assert bool(g.attrs["success"]) is True
            if chi2_before is not None:
                assert float(g.attrs["chi_squared"]) == chi2_before
        assert after["timestamp"] == before["timestamp"]
        assert after["message"] == before["message"]


# ── Series walker: the result's own success flag decides ────────────────────

class _Obj:
    def __init__(self, success):
        self.success = success


@pytest.mark.parametrize("result, ok", [
    ({"success": False}, False),
    ({"success": True}, True),
    ({"chi2": 1.0}, True),          # a result type without a flag
    (_Obj(False), False),
    (_Obj(True), True),
    (object(), True),
])
def test_series_default_honours_the_success_flag(result, ok):
    try:
        from pyirena.gui.series.host import SeriesHostMixin
    except ImportError:     # the Qt shim raises a plain ImportError without Qt
        pytest.skip("Qt not available (pyirena[gui] not installed)")

    assert SeriesHostMixin._series_result_ok(None, result) is ok
