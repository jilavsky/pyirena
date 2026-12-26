"""Igor (.h5xp) export: the Results table lines up with the sample names.

Year-end review 2026, finding 38 (and the h5xp curve-selection bullet of 45).
Every Results wave must hold one value per exported file, in file order, so
that row *i* of ``Rg_L1`` belongs to row *i* of ``SampleNames``.
"""

from __future__ import annotations

import shutil
import sys

import h5py
import numpy as np
import pytest

from pyirena.io.h5xp_extractor import batch_extract_to_h5xp
from pyirena.io.nxcansas_unified import create_nxcansas_file, save_unified_fit_results

Q = np.geomspace(0.001, 0.2, 60)
INTENSITY = 10 * np.exp(-((40 * Q) ** 2) / 3) + 0.1
ERR = 0.05 * INTENSITY


def _make(path, levels=None, bg=0.1):
    create_nxcansas_file(path, Q, INTENSITY, ERR, sample_name=path.stem)
    if levels:
        save_unified_fit_results(path, Q, INTENSITY, INTENSITY, INTENSITY * 0,
                                 levels, bg, 1.0, len(levels), error=ERR)
    return path


def _lvl(Rg):
    return dict(G=1.0, Rg=Rg, B=1e-4, P=4.0)


def _results(out, tool="Unified Fit"):
    with h5py.File(out, "r") as f:
        g = f[f"Packed Data/Results/{tool}"]
        names = [n.decode() if isinstance(n, bytes) else n for n in g["SampleNames"][()]]
        waves = {k: np.asarray(g[k][()]) for k in g if k != "SampleNames"}
    return names, waves


def test_results_rows_align_when_first_file_has_no_fit(tmp_path):
    files = [
        _make(tmp_path / "A_nofit.h5"),
        _make(tmp_path / "B_1level.h5", [_lvl(111.0)], bg=0.2),
        _make(tmp_path / "C_2level.h5", [_lvl(222.0), _lvl(2222.0)], bg=0.3),
    ]
    out = tmp_path / "out.h5xp"
    batch_extract_to_h5xp(files, out, overwrite=True)
    names, waves = _results(out)
    assert names == ["A_nofit", "B_1level", "C_2level"]
    np.testing.assert_array_equal(waves["Rg_L1"], [np.nan, 111.0, 222.0])
    np.testing.assert_array_equal(waves["Rg_L2"], [np.nan, np.nan, 2222.0])
    np.testing.assert_array_equal(waves["background"], [np.nan, 0.2, 0.3])


def test_results_rows_align_when_middle_file_has_fewer_levels(tmp_path):
    files = [
        _make(tmp_path / "A.h5", [_lvl(10.0), _lvl(1000.0)]),
        _make(tmp_path / "B.h5", [_lvl(20.0)]),
        _make(tmp_path / "C.h5", [_lvl(30.0), _lvl(3000.0)]),
    ]
    out = tmp_path / "out.h5xp"
    batch_extract_to_h5xp(files, out, overwrite=True)
    _, waves = _results(out)
    np.testing.assert_array_equal(waves["Rg_L1"], [10.0, 20.0, 30.0])
    np.testing.assert_array_equal(waves["Rg_L2"], [1000.0, np.nan, 3000.0])


def test_population_gap_is_exported(tmp_path):
    """A Modeling file holding only pop_02 exports that population."""
    p = _make(tmp_path / "M.h5")
    r = np.geomspace(10, 1000, 20)
    with h5py.File(p, "a") as f:
        g = f.create_group("entry/modeling_results")
        g.create_dataset("chi_squared", data=1.0)
        g.create_dataset("model_q", data=Q)
        g.create_dataset("model_I", data=INTENSITY)
        pg = g.create_group("pop_02")
        pg.attrs["pop_type"] = "unified_level"
        pg.create_dataset("Rg", data=55.0)
        pg.create_dataset("radius_grid", data=r)
        pg.create_dataset("volume_dist", data=np.ones_like(r))
        pg.attrs["pop_type"] = "size_dist"
    out = tmp_path / "out.h5xp"
    batch_extract_to_h5xp([p], out, overwrite=True)
    _, waves = _results(out, "Modeling")
    np.testing.assert_array_equal(waves["pop_Rg_2"], [55.0])
    with h5py.File(out, "r") as f:
        assert "ModelingVolDist_Pop2_0" in f["Packed Data/SAXS/M"]


def test_no_results_with_temperature_token_does_not_raise(tmp_path):
    p = _make(tmp_path / "S_25C.h5")
    summaries = batch_extract_to_h5xp([p], tmp_path / "out.h5xp", overwrite=True)
    assert summaries[0]["iq_written"]


def test_temperature_wave_goes_into_every_tool_table(tmp_path):
    p = _make(tmp_path / "S_25C.h5", [_lvl(50.0)])
    with h5py.File(p, "a") as f:
        g = f.create_group("entry/modeling_results")
        g.create_dataset("chi_squared", data=2.0)
    out = tmp_path / "out.h5xp"
    batch_extract_to_h5xp([p], out, overwrite=True)
    for tool in ("Unified Fit", "Modeling"):
        _, waves = _results(out, tool)
        np.testing.assert_array_equal(waves["Temperature_C"], [25.0])


def test_same_stem_files_get_distinct_folders(tmp_path):
    a = _make(tmp_path / "S.h5", [_lvl(111.0)])
    (tmp_path / "sub").mkdir()
    b = tmp_path / "sub" / "S.h5"
    _make(b, [_lvl(222.0)])
    (tmp_path / "sub2").mkdir()
    c = tmp_path / "sub2" / "s.h5"           # Igor names are case-insensitive
    shutil.copy(a, c)
    out = tmp_path / "out.h5xp"
    summaries = batch_extract_to_h5xp([a, b, c], out, overwrite=True)
    folders = [s["folder"].rsplit("/", 1)[-1] for s in summaries]
    assert folders == ["S", "S_2", "s_3"]
    names, waves = _results(out)
    assert names == folders
    np.testing.assert_array_equal(waves["Rg_L1"], [111.0, 222.0, 111.0])
    with h5py.File(out, "r") as f:
        assert set(f["Packed Data/SAXS"]) == {"S", "S_2", "s_3"}


# '"' and ':' cannot appear in a Windows file name, so there is no such file to
# export there; the other two characters are legal on every platform.
_NOT_ON_WINDOWS = pytest.mark.skipif(sys.platform == "win32",
                                     reason="character not allowed in Windows file names")


@pytest.mark.parametrize("stem", ["it's", pytest.param('say "x"', marks=_NOT_ON_WINDOWS),
                                  "a;b", pytest.param("a:b", marks=_NOT_ON_WINDOWS)])
def test_illegal_igor_characters_are_replaced(tmp_path, stem):
    p = _make(tmp_path / f"{stem}.h5", [_lvl(10.0)])
    out = tmp_path / "out.h5xp"
    summaries = batch_extract_to_h5xp([p], out, overwrite=True)
    folder = summaries[0]["folder"].rsplit("/", 1)[-1]
    assert not set(folder) & set(":;\"'")
    names, _ = _results(out)
    assert names == [folder]


def test_iq_follows_default_dataset_not_alphabetical(tmp_path):
    """The exported I(Q) is the @default curve, as every tool reads it."""
    p = _make(tmp_path / "zz.h5")
    with h5py.File(p, "a") as f:
        other = f.create_group("entry/AAA_other")
        other.attrs["NX_class"] = "NXsubentry"
        other.attrs["canSAS_class"] = "SASentry"
        sd = other.create_group("sasdata")
        sd.attrs["NX_class"] = "NXdata"
        sd.attrs["canSAS_class"] = "SASdata"
        sd.attrs["signal"] = "I"
        sd.attrs["I_axes"] = "Q"
        sd.create_dataset("Q", data=Q)
        sd.create_dataset("I", data=INTENSITY * 100)
    out = tmp_path / "out.h5xp"
    batch_extract_to_h5xp([p], out, overwrite=True)
    with h5py.File(out, "r") as f:
        r = f["Packed Data/SAXS/zz/r_zz"][()]
    np.testing.assert_allclose(r, INTENSITY)


def test_distributions_are_exported_per_diameter(tmp_path):
    """Igor's SizesDistDiameter / ModelingDia_Pop waves hold D = 2r, and the
    distributions are per Å of diameter, so the area (volume fraction) is
    unchanged. pyIrena wrote the radius there (year-end review 52)."""
    p = _make(tmp_path / "S.h5")
    r = np.geomspace(10, 1000, 40)
    P = 0.02 * np.exp(-0.5 * (np.log(r / 100) / 0.3) ** 2) / (r * 0.3 * np.sqrt(2 * np.pi))
    cumul = np.cumsum(P * np.gradient(r))
    with h5py.File(p, "a") as f:
        g = f.create_group("entry/sizes_results")
        g.create_dataset("Q", data=Q)
        g.create_dataset("intensity_model", data=INTENSITY)
        g.create_dataset("r_grid", data=r)
        g.create_dataset("distribution", data=P)
        g.create_dataset("cumul_vol_dist", data=cumul)
        m = f.create_group("entry/modeling_results")
        m.create_dataset("model_q", data=Q)
        m.create_dataset("model_I", data=INTENSITY)
        pg = m.create_group("pop_01")
        pg.attrs["pop_type"] = "size_dist"
        pg.create_dataset("radius_grid", data=r)
        pg.create_dataset("volume_dist", data=P)
    out = tmp_path / "out.h5xp"
    batch_extract_to_h5xp([p], out, overwrite=True)
    with h5py.File(out, "r") as f:
        s = f["Packed Data/SAXS/S"]
        D = s["SizesDistDiameter_0"][()]
        np.testing.assert_allclose(D, 2 * r)
        np.testing.assert_allclose(s["SizesVolumeDistribution_0"][()], P / 2)
        np.testing.assert_allclose(np.trapezoid(s["SizesVolumeDistribution_0"][()], D),
                                   np.trapezoid(P, r))
        np.testing.assert_allclose(s["CumulativeSizeDist_0"][()], cumul)
        np.testing.assert_allclose(s["CumulativeDistDiameters_0"][()], 2 * r)
        np.testing.assert_allclose(s["ModelingDia_Pop1_0"][()], 2 * r)
        np.testing.assert_allclose(s["ModelingVolDist_Pop1_0"][()], P / 2)
