"""Batch and API data tools accept text input and files without uncertainties.

Before: scaling ``sample.dat`` created its HDF5 sibling, then tried to copy
the *text* file as HDF5, returned None and left ``sample_scaled.dat``
behind. A valid HDF5 file without ``Idev`` (``Error`` present but None)
crashed scaling and averaging.
"""
from __future__ import annotations

import h5py
import numpy as np
import pytest

from pyirena.io.hdf5 import readGenericNXcanSAS
from pyirena.io.nxcansas_unified import create_nxcansas_file

Q = np.geomspace(0.001, 0.3, 80)
I = 10 * np.exp(-(40 * Q) ** 2 / 3) + 0.1


def _text(folder, name="sample.dat", factor=1.0):
    path = folder / name
    rows = np.column_stack([Q, factor * I, 0.03 * factor * I])
    np.savetxt(path, rows, header="Q I dI")
    return path


def _h5(folder, name, error=True, factor=1.0):
    path = folder / name
    create_nxcansas_file(path, Q, factor * I,
                         error=(0.03 * factor * I) if error else None, sample_name="s")
    return path


def _reopen(path):
    return readGenericNXcanSAS(str(path.parent), path.name)


def _only_h5_outputs(folder):
    files = sorted(p.name for p in folder.iterdir())
    assert all(f.endswith(".h5") for f in files), files
    return files


def test_scale_text_input_writes_a_readable_h5(tmp_path):
    from pyirena.batch.manipulate import manipulate_data

    src = _text(tmp_path)
    out = tmp_path / "out"
    res = manipulate_data(str(src), "scale", config={"scale_I": 2.0},
                          output_folder=str(out), verbose=False)
    assert res and res["success"], res
    assert res["output_file"].name == "sample_scaled.h5"
    _only_h5_outputs(out)
    back = _reopen(res["output_file"])
    np.testing.assert_allclose(back["Intensity"], 2.0 * I, rtol=1e-6)
    with h5py.File(res["output_file"], "r") as f:
        src_rec = f["entry/data_manipulation_results/source_file"][()]
    assert (src_rec.decode() if isinstance(src_rec, bytes) else str(src_rec)).endswith("sample.dat")


def test_scale_h5_without_uncertainty_uses_generated_fraction(tmp_path):
    from pyirena.batch.manipulate import manipulate_data
    from pyirena.state.state_manager import text_import_settings

    src = _h5(tmp_path, "noerr.h5", error=False)
    res = manipulate_data(str(src), "scale", config={"scale_I": 3.0},
                          output_folder=str(tmp_path / "out"), verbose=False)
    assert res and res["success"], res
    frac = text_import_settings()["error_fraction"]
    back = _reopen(res["output_file"])
    np.testing.assert_allclose(back["Error"], 3.0 * frac * I, rtol=1e-6)
    with h5py.File(res["output_file"], "r") as f:
        rec = float(f["entry/data_manipulation_results/generated_uncertainty_fraction"][()])
    assert rec == pytest.approx(frac)


def test_average_mixed_inputs(tmp_path):
    from pyirena.batch.manipulate import average_data

    files = [_text(tmp_path, "a.dat"), _h5(tmp_path, "b.h5"),
             _h5(tmp_path, "c.h5", error=False)]
    out = tmp_path / "out"
    res = average_data([str(f) for f in files], output_folder=str(out), verbose=False)
    assert res and res["success"], res
    assert res["output_file"].suffix == ".h5"
    back = _reopen(res["output_file"])
    np.testing.assert_allclose(back["Intensity"], I, rtol=1e-6)


def test_merge_text_inputs(tmp_path):
    from pyirena.batch.merge import merge_data

    a = _text(tmp_path, "low.dat")
    b = _text(tmp_path, "high.dat", factor=1.0)
    out = tmp_path / "merged"
    res = merge_data(str(a), str(b), output_folder=str(out), save_to_nexus=True,
                     verbose=False)
    assert res is not None
    files = _only_h5_outputs(out)
    assert files == ["low_merged.h5"]


def test_api_scale_text_input(tmp_path):
    from pyirena.api.data_ops import scale_data

    src = _text(tmp_path)
    res = scale_data(str(src), scale_I=2.0, output_folder=str(tmp_path / "out"))
    assert "error" not in res, res
    out = tmp_path / "out"
    _only_h5_outputs(out)


def test_failed_save_leaves_no_output(tmp_path, monkeypatch):
    import pyirena.io.nxcansas_data_manipulation as mod

    def boom(*a, **k):
        raise RuntimeError("late failure")

    monkeypatch.setattr(mod, "_append_manipulation_provenance", boom)
    src = _h5(tmp_path, "s.h5")
    out = tmp_path / "out"
    with pytest.raises(RuntimeError):
        mod.save_manipulated_data(out, src, True, Q, I, 0.03 * I, None, "scaled", {})
    assert not any(out.iterdir())
