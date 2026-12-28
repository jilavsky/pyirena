"""ASCII export reads files the way the main reader does.

Year-end review 2026, finding 40: the exporter had its own copy of the curve
reader.  It paired a slit-smeared fit with desmeared data, invented 5 % σ
when ``Idev`` lacked its pointer attribute, rejected Igor-style files and
non-ASCII sample names, and left a half-written file behind on failure.
"""

from __future__ import annotations

import h5py
import numpy as np
import pytest

from pyirena.io import ascii_export
from pyirena.io._nxcansas_common import append_smr_entry
from pyirena.io.ascii_export import export_dataset_to_ascii
from pyirena.io.nxcansas_unified import create_nxcansas_file

Q = np.geomspace(0.001, 0.2, 50)
INTENSITY = 10 * np.exp(-((40 * Q) ** 2) / 3) + 0.1
ERR = 0.05 * INTENSITY


def _rows(path):
    return np.array([[float(x) for x in line.split()]
                     for line in path.read_text(encoding="utf-8").splitlines()
                     if line and not line.startswith("#")])


def _header(path):
    return [line for line in path.read_text(encoding="utf-8").splitlines() if line.startswith("#")]


def test_idev_without_uncertainties_attribute_is_used(tmp_path):
    p = tmp_path / "nounc.h5"
    create_nxcansas_file(p, Q, INTENSITY, 0.02 * INTENSITY, sample_name="s")
    with h5py.File(p, "a") as f:
        del f["entry/s/sasdata/I"].attrs["uncertainties"]
    m = export_dataset_to_ascii(p, tmp_path / "out")
    rows = _rows(m["data"])
    np.testing.assert_allclose(rows[:, 2], 0.02 * INTENSITY, rtol=1e-6)
    assert not any("generated" in line for line in _header(m["data"]))


def test_igor_style_entry_with_bytes_attributes(tmp_path):
    p = tmp_path / "igor.h5"
    with h5py.File(p, "w") as f:
        en = f.create_group("sasentry01")
        en.attrs["NX_class"] = np.bytes_("NXentry")
        en.attrs["canSAS_class"] = np.bytes_("SASentry")
        en.create_dataset("definition", data=np.array([b"NXcanSAS"]))
        sd = en.create_group("sasdata01")
        sd.attrs["NX_class"] = np.bytes_("NXdata")
        sd.attrs["canSAS_class"] = np.bytes_("SASdata")
        sd.attrs["signal"] = np.bytes_("I")
        sd.attrs["I_axes"] = np.bytes_("Q")
        sd.create_dataset("I", data=INTENSITY).attrs["uncertainties"] = np.bytes_("Idev")
        sd.create_dataset("Q", data=Q)
        sd.create_dataset("Idev", data=ERR)
    m = export_dataset_to_ascii(p, tmp_path / "out")
    rows = _rows(m["data"])
    np.testing.assert_allclose(rows[:, 1], INTENSITY, rtol=1e-6)
    np.testing.assert_allclose(rows[:, 2], ERR, rtol=1e-6)


def test_non_ascii_sample_name(tmp_path):
    p = tmp_path / "uml.h5"
    create_nxcansas_file(p, Q, INTENSITY, ERR, sample_name="Müller_25°C")
    m = export_dataset_to_ascii(p, tmp_path / "out")
    text = m["data"].read_text(encoding="ascii")
    assert "Muller_25degC" in text
    assert len(_rows(m["data"])) == Q.size


def test_slit_smeared_modeling_fit_is_paired_with_smeared_data(tmp_path):
    p = tmp_path / "smr.h5"
    create_nxcansas_file(p, Q, INTENSITY, ERR, sample_name="s")
    append_smr_entry(p, "s", Q, 3 * INTENSITY, 3 * ERR, 0.03)
    with h5py.File(p, "a") as f:
        g = f.create_group("entry/modeling_results")
        g.attrs["timestamp"] = "t"
        g.attrs["slit_length"] = 0.03
        g.attrs["data_is_slit_smeared"] = True
        g.create_dataset("chi_squared", data=1.0)
        g.create_dataset("model_q", data=Q)
        g.create_dataset("model_I", data=3 * INTENSITY)
    m = export_dataset_to_ascii(p, tmp_path / "out", model_flags={"mod": True})
    mod_file = m["models"][0]
    rows = _rows(mod_file)
    np.testing.assert_allclose(rows[:, 2], 3 * INTENSITY, rtol=1e-5)
    np.testing.assert_allclose(rows[:, 3], 3 * ERR, rtol=1e-5)
    hdr = "\n".join(_header(mod_file))
    assert "slit_length 1/A = 0.03" in hdr
    assert "_SMR" in hdr


def test_pinhole_fit_keeps_desmeared_data(tmp_path):
    p = tmp_path / "pin.h5"
    create_nxcansas_file(p, Q, INTENSITY, ERR, sample_name="s")
    append_smr_entry(p, "s", Q, 3 * INTENSITY, 3 * ERR, 0.03)
    q_fit = Q[5:40:2] * 1.01            # off-grid: data must be interpolated
    with h5py.File(p, "a") as f:
        g = f.create_group("entry/modeling_results")
        g.attrs["timestamp"] = "t"
        g.create_dataset("chi_squared", data=1.0)
        g.create_dataset("model_q", data=q_fit)
        g.create_dataset("model_I", data=np.ones_like(q_fit))
    m = export_dataset_to_ascii(p, tmp_path / "out", model_flags={"mod": True})
    rows = _rows(m["models"][0])
    expected = 10 * np.exp(-((40 * q_fit) ** 2) / 3) + 0.1
    np.testing.assert_allclose(rows[:, 2], expected, rtol=1e-2)
    assert any("interpolated" in line for line in _header(m["models"][0]))


def test_failed_write_leaves_no_partial_file(tmp_path, monkeypatch):
    p = tmp_path / "s.h5"
    create_nxcansas_file(p, Q, INTENSITY, ERR, sample_name="s")

    def boom(v, precision, delimiter):
        raise RuntimeError("disk full")

    monkeypatch.setattr(ascii_export, "_format_value", boom)
    out = tmp_path / "out"
    with pytest.raises(RuntimeError):
        export_dataset_to_ascii(p, out)
    assert list(out.iterdir()) == []
