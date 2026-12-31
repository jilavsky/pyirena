"""
Round-trip tests for the io/nxcansas_* save/load pairs.

These guard the on-disk NXcanSAS file format: every writer is exercised
against its reader (or h5py directly) on a tmp_path file, and the values
that come back must equal the values that went in.
"""

import h5py
import numpy as np
import pytest

from pyirena.io.hdf5 import find_matching_groups, readGenericNXcanSAS
from pyirena.io.nxcansas_unified import (
    create_nxcansas_file,
    load_unified_fit_results,
    save_unified_fit_results,
)


def _sasdata(f):
    """Locate the sasdata group the same way the readers do."""
    paths = find_matching_groups(
        f, required_attributes={"canSAS_class": "SASdata"}, required_items={}
    )
    assert paths, "no SASdata group found"
    return f[paths[0]]


# ---------------------------------------------------------------------------
# Shared synthetic data
# ---------------------------------------------------------------------------

@pytest.fixture
def q_i_err():
    q = np.logspace(-3, -0.5, 200)
    intensity = 100.0 * np.exp(-q**2 * 50.0**2 / 3.0) + 1e-4 * q**-4 + 0.01
    error = 0.02 * intensity
    return q, intensity, error


@pytest.fixture
def nx_file(tmp_path, q_i_err):
    """A fresh NXcanSAS data file to attach results to."""
    q, intensity, error = q_i_err
    path = tmp_path / "sample.h5"
    create_nxcansas_file(path, q, intensity, error=error, sample_name="sample")
    return path


# ---------------------------------------------------------------------------
# create_nxcansas_file
# ---------------------------------------------------------------------------

class TestCreateNxcansasFile:
    def test_arrays_round_trip(self, nx_file, q_i_err):
        q, intensity, error = q_i_err
        with h5py.File(nx_file, "r") as f:
            grp = _sasdata(f)
            np.testing.assert_allclose(grp["Q"][:], q)
            np.testing.assert_allclose(grp["I"][:], intensity)
            np.testing.assert_allclose(grp["Idev"][:], error)

    def test_canSAS_attributes(self, nx_file):
        with h5py.File(nx_file, "r") as f:
            assert f["entry"].attrs["NX_class"] == "NXentry"
            assert _sasdata(f).attrs["canSAS_class"] == "SASdata"

    def test_dq_written_when_given(self, tmp_path, q_i_err):
        q, intensity, error = q_i_err
        dq = 0.01 * q
        path = tmp_path / "with_dq.h5"
        create_nxcansas_file(path, q, intensity, error=error, dq=dq)
        with h5py.File(path, "r") as f:
            np.testing.assert_allclose(_sasdata(f)["Qdev"][:], dq)

    def test_core_loader_reads_it_back(self, nx_file, q_i_err):
        from pyirena.core.unified import load_data_from_nxcansas
        q, intensity, error = q_i_err
        data = load_data_from_nxcansas(str(nx_file))
        np.testing.assert_allclose(data["Q"], q)
        np.testing.assert_allclose(data["Intensity"], intensity)


# ---------------------------------------------------------------------------
# Unified Fit results
# ---------------------------------------------------------------------------

def _unified_levels():
    return [
        {"G": 100.0, "Rg": 50.0, "B": 1e-4, "P": 4.0, "RgCutoff": 0.0,
         "ETA": 0.0, "PACK": 0.0, "correlated": False},
        {"G": 5000.0, "Rg": 400.0, "B": 1e-8, "P": 3.2, "RgCutoff": 50.0,
         "ETA": 0.0, "PACK": 0.0, "correlated": False},
    ]


class TestUnifiedFitRoundTrip:
    def test_round_trip(self, nx_file, q_i_err):
        q, intensity, error = q_i_err
        model = intensity * 1.01
        save_unified_fit_results(
            nx_file, q, intensity, model, intensity - model,
            levels=_unified_levels(), background=0.03,
            chi_squared=1.7, num_levels=2, error=error,
        )
        loaded = load_unified_fit_results(nx_file)
        assert loaded["num_levels"] == 2
        assert loaded["background"] == pytest.approx(0.03)
        assert loaded["chi_squared"] == pytest.approx(1.7)
        np.testing.assert_allclose(loaded["Q"], q)
        np.testing.assert_allclose(loaded["intensity_model"], model)
        for sent, back in zip(_unified_levels(), loaded["levels"]):
            for key in ("G", "Rg", "B", "P"):
                assert back[key] == pytest.approx(sent[key]), key

    def test_second_save_overwrites(self, nx_file, q_i_err):
        q, intensity, error = q_i_err
        model = intensity * 1.01
        for chi2 in (5.0, 1.2):
            save_unified_fit_results(
                nx_file, q, intensity, model, intensity - model,
                levels=_unified_levels()[:1], background=0.0,
                chi_squared=chi2, num_levels=1, error=error,
            )
        loaded = load_unified_fit_results(nx_file)
        assert loaded["chi_squared"] == pytest.approx(1.2)
        assert loaded["num_levels"] == 1

    def test_level_err_keys_with_uncertainties(self, nx_file, q_i_err):
        """GUI level dicts carry <param>_err keys AND uncertainties is passed.

        Regression: the writer created ``G_err`` from the level dict, then
        again from ``uncertainties`` -> "name already exists" on Store in File.
        """
        q, intensity, error = q_i_err
        model = intensity * 1.01
        levels = _unified_levels()[:1]
        levels[0].update({"G_err": 1.5, "Rg_err": 0.7})
        unc = {"levels": [{"G": 2.0, "Rg": 0.7, "B": 0.0}], "background": 0.001}
        save_unified_fit_results(
            nx_file, q, intensity, model, intensity - model,
            levels=levels, background=0.03, chi_squared=1.7,
            num_levels=1, error=error, uncertainties=unc,
        )
        with h5py.File(nx_file, "r") as f:
            lvl = f["entry/unified_fit_results/level_1"]
            assert float(lvl["G_err"][()]) == pytest.approx(2.0)
            assert float(lvl["Rg_err"][()]) == pytest.approx(0.7)

    def test_load_result_dispatcher(self, nx_file, q_i_err):
        from pyirena.io.results import load_result
        q, intensity, error = q_i_err
        model = intensity * 1.01
        save_unified_fit_results(
            nx_file, q, intensity, model, intensity - model,
            levels=_unified_levels(), background=0.03,
            chi_squared=1.7, num_levels=2, error=error,
        )
        r = load_result(nx_file, "unified_fit")
        assert r["found"] is True
        assert r["chi_squared"] == pytest.approx(1.7)
        assert len(r["levels"]) == 2

    def test_load_result_not_found(self, nx_file):
        from pyirena.io.results import load_result
        r = load_result(nx_file, "unified_fit")
        assert r["found"] is False


# ---------------------------------------------------------------------------
# result_kind: fitted vs calculated (Modeling and Unified Fit)
# ---------------------------------------------------------------------------

def _modeling_result():
    """A small Modeling fit with a Monte-Carlo σ attached."""
    from pyirena.core.modeling import ModelingConfig, ModelingEngine, SizeDistPopulation
    q = np.geomspace(1e-3, 0.3, 80)
    pop = SizeDistPopulation()
    pop.enabled = True
    cfg = ModelingConfig(populations=[pop], background=0.01)
    eng = ModelingEngine()
    I_true, _, _, _ = eng.total_intensity_maybe_smeared(cfg, q, use_cache=True)
    res = eng.fit(cfg, q, I_true * 1.01, I_true * 0.02)
    res.params_std = {"background": 1e-3, "pop1_scale": 2e-4}
    return res


_FIT_QUALITY = {"chi2_reduced": 1.1, "n_points": 80, "n_params": 3}


class TestResultKindRoundTrip:
    """``result_kind`` on entry/modeling_results and entry/unified_fit_results.

    A calculated model (stored without a fit) carries χ² NaN and none of the
    fit-only items, whatever the caller passes; a file without the attribute
    is read as a fit.
    """

    def test_modeling_fitted(self, tmp_path):
        from pyirena.io.nxcansas_modeling import load_modeling_results, save_modeling_results
        res = _modeling_result()
        out = tmp_path / "m.h5"
        save_modeling_results(out, res, fit_quality=_FIT_QUALITY)
        back = load_modeling_results(out)
        assert back["result_kind"] == "fitted"
        assert back["chi_squared"] == pytest.approx(res.chi_squared)
        assert back["background_err"] == pytest.approx(1e-3)
        assert back["fit_quality"] is not None

    def test_modeling_calculated(self, tmp_path):
        from pyirena.io.nxcansas_modeling import load_modeling_results, save_modeling_results
        res = _modeling_result()
        out = tmp_path / "m.h5"
        save_modeling_results(out, res, fit_quality=_FIT_QUALITY, result_kind="calculated")
        back = load_modeling_results(out)
        assert back["result_kind"] == "calculated"
        assert np.isnan(back["chi_squared"]) and np.isnan(back["reduced_chi_squared"])
        np.testing.assert_allclose(back["model_I"], res.model_I)
        assert back["residuals"] is not None                 # residuals are kept
        assert back["params_std"] == {} and back["background_err"] is None
        assert back["fit_quality"] is None
        with h5py.File(out, "r") as f:
            assert "pop1_scale_err" not in f["entry/modeling_results/pop_01"]

    def test_unified_fitted(self, nx_file, q_i_err):
        q, intensity, error = q_i_err
        model = intensity * 1.01
        save_unified_fit_results(
            nx_file, q, intensity, model, intensity - model,
            levels=_unified_levels(), background=0.03, chi_squared=1.7,
            num_levels=2, error=error, fit_q_range=(q[0], q[-1]),
        )
        loaded = load_unified_fit_results(nx_file)
        assert loaded["result_kind"] == "fitted"
        assert loaded["chi_squared"] == pytest.approx(1.7)

    def test_unified_calculated(self, nx_file, q_i_err):
        q, intensity, error = q_i_err
        model = intensity * 1.01
        levels = _unified_levels()[:1]
        levels[0]["G_err"] = 1.5
        save_unified_fit_results(
            nx_file, q, intensity, model, intensity - model,
            levels=levels, background=0.03, chi_squared=1.7, num_levels=1,
            error=error, uncertainties={"levels": [{"G": 2.0}], "background": 1e-3},
            fit_quality=_FIT_QUALITY, fit_q_range=(q[0], q[-1]),
            result_kind="calculated",
        )
        loaded = load_unified_fit_results(nx_file)
        assert loaded["result_kind"] == "calculated"
        assert np.isnan(loaded["chi_squared"])               # 1.7 passed, NaN written
        assert loaded["background_err"] is None
        assert loaded["fit_quality"] is None
        np.testing.assert_allclose(loaded["intensity_model"], model)
        with h5py.File(nx_file, "r") as f:
            grp = f["entry/unified_fit_results"]
            assert "G_err" not in grp["level_1"]
            assert "fit_q_min" not in grp.attrs

    def test_files_without_the_attribute_are_fits(self, nx_file, q_i_err):
        from pyirena.io.result_kind import read_result_kind, stored_result_kind
        q, intensity, error = q_i_err
        assert stored_result_kind(nx_file, "unified_fit_results") is None
        save_unified_fit_results(
            nx_file, q, intensity, intensity, np.zeros_like(q),
            levels=_unified_levels()[:1], background=0.0, chi_squared=1.0,
            num_levels=1, result_kind="calculated",
        )
        assert stored_result_kind(nx_file, "unified_fit_results") == "calculated"
        with h5py.File(nx_file, "a") as f:
            del f["entry/unified_fit_results"].attrs["result_kind"]
        assert load_unified_fit_results(nx_file)["result_kind"] == "fitted"
        assert stored_result_kind(nx_file, "unified_fit_results") == "fitted"
        assert read_result_kind({"result_kind": b"calculated"}) == "calculated"

    @pytest.mark.parametrize("writer", ["modeling", "unified"])
    def test_writers_refuse_an_unknown_kind(self, tmp_path, q_i_err, writer):
        from pyirena.io.nxcansas_modeling import save_modeling_results
        q, intensity, _ = q_i_err
        with pytest.raises(ValueError, match="result_kind"):
            if writer == "modeling":
                save_modeling_results(tmp_path / "m.h5", _modeling_result(),
                                      result_kind="guess")
            else:
                save_unified_fit_results(
                    tmp_path / "u.h5", q, intensity, intensity, np.zeros_like(q),
                    levels=_unified_levels()[:1], background=0.0, chi_squared=1.0,
                    num_levels=1, result_kind="guess")


# ---------------------------------------------------------------------------
# Size distribution results
# ---------------------------------------------------------------------------

class TestSizesRoundTrip:
    def test_round_trip(self, nx_file, q_i_err):
        from pyirena.io.nxcansas_sizes import load_sizes_results, save_sizes_results
        q, intensity, error = q_i_err
        r_grid = np.logspace(1, 3, 60)
        dist = np.exp(-((np.log(r_grid) - np.log(100.0)) ** 2))
        params = {
            "method": "regularization",
            "shape": "spheroid",
            "volume_fraction": 0.0123,
            "chi_squared": 0.98,
            "aspect_ratio": 1.0,
        }
        save_sizes_results(
            nx_file, q, intensity, intensity * 0.99, intensity * 0.01,
            r_grid, dist, params, intensity_error=error,
        )
        loaded = load_sizes_results(nx_file)
        np.testing.assert_allclose(loaded["r_grid"], r_grid)
        np.testing.assert_allclose(loaded["distribution"], dist)
        # loader returns scalar metadata flat, not under 'params'
        assert loaded["method"] == "regularization"
        assert loaded["volume_fraction"] == pytest.approx(0.0123)

    def test_load_result_dispatcher(self, nx_file, q_i_err):
        from pyirena.io.nxcansas_sizes import save_sizes_results
        from pyirena.io.results import load_result
        q, intensity, error = q_i_err
        r_grid = np.logspace(1, 3, 60)
        dist = np.exp(-((np.log(r_grid) - np.log(100.0)) ** 2))
        save_sizes_results(
            nx_file, q, intensity, intensity * 0.99, intensity * 0.01,
            r_grid, dist,
            {"method": "regularization", "volume_fraction": 0.0123},
            intensity_error=error,
        )
        r = load_result(nx_file, "size_distribution")
        assert r["found"] is True
        np.testing.assert_allclose(r["r_grid"], r_grid)


# ---------------------------------------------------------------------------
# Simple fits results (via a real Guinier fit — fast)
# ---------------------------------------------------------------------------

class TestSimpleFitRoundTrip:
    def test_round_trip(self, nx_file):
        from pyirena.core.simple_fits import SimpleFitModel
        from pyirena.io.nxcansas_simple_fits import (
            load_simple_fit_results,
            save_simple_fit_results,
        )
        rng = np.random.default_rng(0)
        q = np.linspace(0.002, 0.02, 80)
        true_G, true_Rg = 500.0, 40.0
        intensity = true_G * np.exp(-q**2 * true_Rg**2 / 3.0)
        intensity *= 1.0 + 0.01 * rng.standard_normal(len(q))
        err = 0.01 * intensity

        m = SimpleFitModel()          # defaults to the Guinier model
        result = m.fit(q, intensity, err)
        assert result.get("success", True)

        save_simple_fit_results(nx_file, result, model_obj=m,
                                intensity_data=intensity, intensity_error=err)
        loaded = load_simple_fit_results(nx_file)
        assert loaded["model"] == "Guinier"
        # Fitted Rg must survive the round trip and be near the truth
        rg = loaded["params"].get("Rg")
        assert rg == pytest.approx(true_Rg, rel=0.05)


# ---------------------------------------------------------------------------
# WAXS peak fit results
# ---------------------------------------------------------------------------

class TestWaxsPeakFitRoundTrip:
    def test_round_trip(self, nx_file):
        from pyirena.io.nxcansas_waxs_peakfit import (
            load_waxs_peakfit_results,
            save_waxs_peakfit_results,
        )
        q = np.linspace(1.0, 4.0, 300)
        # save() expects Igor-style parameter dicts: {name: {"value":..., "lo":..., "hi":...}}
        peaks = [
            {"shape": "Gauss",
             "A": {"value": 50.0}, "Q0": {"value": 2.0}, "FWHM": {"value": 0.05}},
            {"shape": "Lorentz",
             "A": {"value": 20.0}, "Q0": {"value": 3.1}, "FWHM": {"value": 0.08}},
        ]
        result = {
            "peaks": peaks,
            "peaks_std": [{"Q0": 0.001}, {"Q0": 0.002}],
            "bg_shape": "Constant",
            "bg_params": {"bg0": {"value": 1.5}},
            "bg_params_std": {"bg0": 0.1},
            "chi2": 2.5,
            "reduced_chi2": 1.1,
            "dof": 290,
            "I_model": np.ones_like(q),
        }
        save_waxs_peakfit_results(nx_file, result, q)
        loaded = load_waxs_peakfit_results(nx_file)
        assert len(loaded["peaks"]) == 2
        p0 = loaded["peaks"][0]
        assert p0["shape"] == "Gauss"
        # loader returns Igor-style {name: {"value": ...}} dicts, like save input
        assert p0["Q0"]["value"] == pytest.approx(2.0)
        assert p0["A"]["value"] == pytest.approx(50.0)
        assert loaded["bg_params"]["bg0"]["value"] == pytest.approx(1.5)
        # a derived peak area must always be present
        assert p0["area"] > 0


# ---------------------------------------------------------------------------
# Fractal aggregates (tiny aggregate — fast)
# ---------------------------------------------------------------------------

class TestFractalAggregateRoundTrip:
    def test_save_list_load(self, nx_file):
        from pyirena.core.fractals import GrowthConfig, grow_aggregate
        from pyirena.io.nxcansas_fractals import (
            list_fractal_aggregates,
            load_fractal_aggregate,
            save_fractal_aggregate,
        )
        agg = grow_aggregate(GrowthConfig(z=30, seed=42))
        group_path = save_fractal_aggregate(nx_file, agg)

        listed = list_fractal_aggregates(nx_file)
        assert any(entry["group_path"] == group_path for entry in listed)

        loaded = load_fractal_aggregate(nx_file, group_path)
        np.testing.assert_array_equal(loaded.positions, agg.positions)
        assert loaded.uuid == agg.uuid


# ---------------------------------------------------------------------------
# Data manipulation / merge writers
# ---------------------------------------------------------------------------

class TestSaveManipulatedData:
    def test_nxcansas_source_round_trip(self, tmp_path, nx_file, q_i_err):
        from pyirena.io.nxcansas_data_manipulation import save_manipulated_data
        q, intensity, error = q_i_err
        out_dir = tmp_path / "out"
        scaled = intensity * 2.0
        out = save_manipulated_data(
            out_dir, nx_file, True, q, scaled, error, None,
            operation="scaled", provenance={"factor": 2.0},
        )
        assert out.exists()
        assert out.name == "sample_scaled.h5"
        with h5py.File(out, "r") as f:
            np.testing.assert_allclose(_sasdata(f)["I"][:], scaled)
            prov = f["entry/data_manipulation_results"]
            assert prov.attrs["NX_class"] == "NXprocess"
            assert float(prov["factor"][()]) == pytest.approx(2.0)

    def test_strips_nonpositive_points(self, tmp_path, nx_file, q_i_err):
        from pyirena.io.nxcansas_data_manipulation import save_manipulated_data
        q, intensity, error = q_i_err
        bad = intensity.copy()
        bad[:5] = -1.0          # subtraction artifacts
        bad[10] = np.nan
        out = save_manipulated_data(
            tmp_path / "out", nx_file, True, q, bad, error, None,
            operation="sub", provenance={},
        )
        with h5py.File(out, "r") as f:
            I = _sasdata(f)["I"][:]
            assert len(I) == len(q) - 6
            assert (I > 0).all()

    def test_refuses_degenerate_output(self, tmp_path, nx_file, q_i_err):
        from pyirena.io.nxcansas_data_manipulation import save_manipulated_data
        q, intensity, error = q_i_err
        with pytest.raises(ValueError):
            save_manipulated_data(
                tmp_path / "out", nx_file, True, q, -np.abs(intensity), error,
                None, operation="sub", provenance={},
            )


class TestSaveMergedData:
    def test_round_trip_with_provenance(self, tmp_path, nx_file, q_i_err):
        from pyirena.io.nxcansas_data_merge import save_merged_data
        q, intensity, error = q_i_err
        merged_I = intensity * 1.5
        out = save_merged_data(
            tmp_path / "out", nx_file, True, q, merged_I, error, None,
            merge_result_dict={"scale": 1.5, "q_shift": 0.0, "background": 0.0,
                               "chi_squared": 1.0, "q_overlap_min": 0.01,
                               "q_overlap_max": 0.02, "scale_dataset": "DS2",
                               "fit_scale": True, "fit_qshift": False,
                               "split_at_left_cursor": False},
        )
        assert out.name == "sample_merged.h5"
        with h5py.File(out, "r") as f:
            np.testing.assert_allclose(_sasdata(f)["I"][:], merged_I)
            prov = f["entry/data_merge_results"]
            assert float(prov["scale"][()]) == pytest.approx(1.5)

    def test_existing_results_stripped_from_copy(self, tmp_path, nx_file, q_i_err):
        """Old fit results must NOT survive into the merged output file."""
        from pyirena.io.nxcansas_data_merge import save_merged_data
        q, intensity, error = q_i_err
        model = intensity * 1.01
        save_unified_fit_results(
            nx_file, q, intensity, model, intensity - model,
            levels=_unified_levels()[:1], background=0.0,
            chi_squared=1.0, num_levels=1, error=error,
        )
        out = save_merged_data(
            tmp_path / "out", nx_file, True, q, intensity, error, None,
            merge_result_dict={"scale": 1.0},
        )
        with h5py.File(out, "r") as f:
            assert "entry/unified_fit_results" not in f


class TestResolutionMetadata:
    """dQl (scalar slit length) must never be read back as a per-point dQ.

    NXcanSAS lets slit-smeared data declare ``Q@resolutions='dQl'`` with no
    per-point width at all. Reading that scalar into ``dQ`` made every
    consumer that indexes dQ raise, and made ``scale`` write the slit length
    back out as a 0-d ``Qdev`` — corrupting the file's resolution metadata.
    """

    @staticmethod
    def _make(path, dq=None):
        q = np.logspace(-3, -0.5, 50)
        intensity = 1000 * np.exp(-((q * 60) ** 2) / 3) + 0.5
        create_nxcansas_file(path, q, intensity, intensity * 0.02, dq=dq, sample_name="s")
        return q

    def test_dql_only_file_reads_dq_as_none(self, tmp_path):
        from pyirena.io._nxcansas_common import append_dql

        fp = tmp_path / "a.h5"
        self._make(fp)
        append_dql(fp, 0.018)
        data = readGenericNXcanSAS(str(tmp_path), "a.h5")
        assert data["dQ"] is None                      # not the 0.018 scalar
        assert data["slit_length"] == pytest.approx(0.018)
        assert data["is_slit_smeared"] is True

    def test_per_point_resolution_still_read_when_present(self, tmp_path):
        from pyirena.io._nxcansas_common import append_dql

        fp = tmp_path / "b.h5"
        q = self._make(fp, dq=np.logspace(-3, -0.5, 50) * 0.01)
        append_dql(fp, 0.018)
        data = readGenericNXcanSAS(str(tmp_path), "b.h5")
        assert data["dQ"] is not None
        assert np.asarray(data["dQ"]).shape == q.shape
        assert data["slit_length"] == pytest.approx(0.018)

    def test_writer_ignores_a_scalar_dq(self, tmp_path):
        """A slit length passed as dq must not become a 0-d Qdev."""
        fp = tmp_path / "c.h5"
        q = np.logspace(-3, -0.5, 50)
        intensity = np.ones_like(q)
        create_nxcansas_file(fp, q, intensity, intensity * 0.02, dq=0.018, sample_name="c")
        with h5py.File(fp, "r") as f:
            grp = _sasdata(f)
            assert "Qdev" not in grp
            assert "resolutions" not in dict(grp["Q"].attrs)

    def test_writer_ignores_a_wrong_length_dq(self, tmp_path):
        fp = tmp_path / "d.h5"
        q = np.logspace(-3, -0.5, 50)
        intensity = np.ones_like(q)
        create_nxcansas_file(
            fp, q, intensity, intensity * 0.02, dq=np.arange(7.0), sample_name="d"
        )
        with h5py.File(fp, "r") as f:
            assert "Qdev" not in _sasdata(f)

    def test_legacy_file_with_scalar_qdev_is_tolerated(self, tmp_path):
        """Files already written with the 0-d Qdev must still read cleanly."""
        fp = tmp_path / "legacy.h5"
        self._make(fp)
        with h5py.File(fp, "a") as f:
            grp = _sasdata(f)
            grp.create_dataset("Qdev", data=0.018)
            grp["Q"].attrs["resolutions"] = "Qdev"
        data = readGenericNXcanSAS(str(tmp_path), "legacy.h5")
        assert data["dQ"] is None

    def test_core_operations_survive_a_scalar_dq(self):
        """Defence in depth: core must tolerate a scalar from any source."""
        from pyirena.core.data_manipulation import (
            DataManipulation,
            ScaleConfig,
            TrimConfig,
        )

        q = np.logspace(-3, -0.5, 50)
        intensity = np.ones_like(q)
        scalar_dq = np.float64(0.018)

        trimmed = DataManipulation.trim(
            q, intensity, intensity * 0.02, scalar_dq, TrimConfig(0.01, 0.1)
        )
        assert trimmed.dQ is None
        scaled = DataManipulation.scale(
            q, intensity, intensity * 0.02, scalar_dq, ScaleConfig(scale_I=2.0)
        )
        assert scaled.dQ is None
        averaged = DataManipulation.average(
            [(q, intensity, intensity * 0.02, scalar_dq)] * 2
        )
        assert averaged.dQ is None


# ---------------------------------------------------------------------------
# Carbon model
# ---------------------------------------------------------------------------

class TestCarbonFitRoundTrip:
    """entry/carbon_fit_results — arrays, params, derived, and the setup."""

    @pytest.fixture
    def fitted(self):
        from pyirena.core.carbon_fit import CarbonFitModel

        model = CarbonFitModel()
        model.background.use_roughness = True
        model.saxs.use_fractal = True
        model.waxs.envelope = 'crumpled'
        model.waxs.link_D_to_saxs = True
        model.q_min, model.q_max = 1e-3, 4.0
        q = np.logspace(-3, 0.6, 300)
        return model, model.fit(q, model.evaluate(q))

    def test_arrays_and_scalars_round_trip(self, nx_file, fitted):
        from pyirena.io.nxcansas_carbon_fit import (
            load_carbon_fit_results,
            save_carbon_fit_results,
        )

        model, result = fitted
        save_carbon_fit_results(nx_file, result, model)
        back = load_carbon_fit_results(nx_file)

        np.testing.assert_allclose(back["Q"], result.q)
        np.testing.assert_allclose(back["I_model"], result.I_model)
        np.testing.assert_allclose(back["I_porod"], result.I_porod)
        np.testing.assert_allclose(back["I_mp"], result.I_mp)
        np.testing.assert_allclose(back["I_waxs"], result.I_waxs)
        # The three components must still add up after the round trip.
        np.testing.assert_allclose(
            back["I_porod"] + back["I_mp"] + back["I_waxs"], back["I_model"])
        assert back["chi_squared"] == pytest.approx(result.chi_squared)
        assert back["n_points"] == result.n_points
        assert back["saxs_mode"] == "fractal"
        assert back["waxs_envelope"] == "crumpled"
        assert back["formula"] == "C"

    def test_parameter_keys_come_back_dotted(self, nx_file, fitted):
        """Stored flat on disk, handed back in the model's own spelling."""
        from pyirena.io.nxcansas_carbon_fit import (
            load_carbon_fit_results,
            save_carbon_fit_results,
        )

        model, result = fitted
        save_carbon_fit_results(nx_file, result, model)

        with h5py.File(nx_file, "r") as f:
            names = set(f["entry/carbon_fit_results/params"].keys())
        assert "background_S_macro" in names
        assert "peak_002_Q0" in names
        assert not any("." in n for n in names)

        back = load_carbon_fit_results(nx_file)
        assert back["params"].keys() == result.params.keys()
        for key, value in result.params.items():
            assert back["params"][key] == pytest.approx(value)

    def test_derived_quantities_survive(self, nx_file, fitted):
        from pyirena.io.nxcansas_carbon_fit import (
            load_carbon_fit_results,
            save_carbon_fit_results,
        )

        model, result = fitted
        save_carbon_fit_results(nx_file, result, model)
        back = load_carbon_fit_results(nx_file)
        for key in ("S_part_m2_g", "S_mp_m2_g", "rho_struc", "L_c", "N_layers",
                    "d002", "d100", "peak_002_d"):
            assert back["derived"][key] == pytest.approx(result.derived[key],
                                                         nan_ok=True)

        with h5py.File(nx_file, "r") as f:
            assert f["entry/carbon_fit_results/derived/S_part_m2_g"].attrs[
                "units"] == "m^2/g"
            assert f["entry/carbon_fit_results/derived/d002"].attrs[
                "units"] == "angstrom"

    def test_embedded_setup_rebuilds_the_model(self, nx_file, fitted):
        """The file alone is enough to reopen and refit — no config needed."""
        from pyirena.io.nxcansas_carbon_fit import (
            load_carbon_fit_model,
            save_carbon_fit_results,
        )

        model, result = fitted
        save_carbon_fit_results(nx_file, result, model)
        restored = load_carbon_fit_model(nx_file)
        assert restored is not None
        assert restored.to_dict() == model.to_dict()

    def test_refitting_replaces_rather_than_merges(self, nx_file, fitted):
        """A second save must not leave a peak from the first one behind."""
        from pyirena.io.nxcansas_carbon_fit import (
            load_carbon_fit_results,
            save_carbon_fit_results,
        )

        model, result = fitted
        save_carbon_fit_results(nx_file, result, model)
        model.peaks = [p for p in model.peaks if p.label != '100']
        q = np.logspace(-3, 0.6, 300)
        save_carbon_fit_results(nx_file, model.fit(q, model.evaluate(q)), model)

        back = load_carbon_fit_results(nx_file)
        assert not any("peak.100" in k for k in back["params"])
        assert back["n_peaks"] == 1

    def test_group_is_stripped_when_data_is_derived(self, nx_file, fitted):
        """Results must not leak into a file seeded from this one."""
        from pyirena.io._nxcansas_common import PYIRENA_RESULT_GROUPS

        assert "entry/carbon_fit_results" in PYIRENA_RESULT_GROUPS

    def test_batch_path_fits_and_saves(self, nx_file, tmp_path, fitted):
        """The headless path writes the same group the GUI does."""
        import json

        from pyirena.batch.carbon_fit import fit_carbon_from_config
        from pyirena.io.nxcansas_carbon_fit import load_carbon_fit_results

        model, _ = fitted
        cfg = tmp_path / "cfg.json"
        cfg.write_text(json.dumps({
            "_pyirena_config": {"tool": "carbon_fit"},
            "carbon_fit": model.to_dict(),
        }), encoding="utf-8")

        res = fit_carbon_from_config(nx_file, cfg, save_to_nexus=True)
        assert res["success"], res["message"]
        back = load_carbon_fit_results(nx_file)
        assert back["params"] == pytest.approx(res["params"])

    def test_batch_reports_a_missing_section_instead_of_raising(self, nx_file, tmp_path):
        import json

        from pyirena.batch.carbon_fit import fit_carbon_from_config

        cfg = tmp_path / "empty.json"
        cfg.write_text(json.dumps({"_pyirena_config": {"tool": "x"}}), encoding="utf-8")
        res = fit_carbon_from_config(nx_file, cfg)
        assert res["success"] is False
        assert "carbon_fit" in res["message"]

    def test_report_section_renders(self, nx_file, fitted):
        from pyirena.core.reporting import build_report
        from pyirena.io.nxcansas_carbon_fit import (
            load_carbon_fit_results,
            save_carbon_fit_results,
        )

        model, result = fitted
        save_carbon_fit_results(nx_file, result, model)
        md = build_report(str(nx_file),
                          carbon_fit_results=load_carbon_fit_results(nx_file))
        assert "## Carbon model" in md
        assert "Total particle surface area (BET-comparable)" in md
        assert "Stack height L_c" in md
        # Teubner-Strey rows must be absent in fractal mode.
        assert "Amphiphilicity" not in md
