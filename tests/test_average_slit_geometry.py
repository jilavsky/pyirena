"""Averaging must not mix slit geometries or inherit the first file's.

Before, averaging one pinhole and one slit-smeared file of equal Q and I
succeeded in both orders, and the output's slit length depended only on
which file came first.
"""
from __future__ import annotations

import numpy as np
import pytest

from pyirena.core.data_manipulation import DataManipulation
from pyirena.io._nxcansas_common import append_dql
from pyirena.io.hdf5 import readGenericNXcanSAS
from pyirena.io.nxcansas_unified import create_nxcansas_file

Q = np.geomspace(0.001, 0.2, 100)
I = 10 * np.exp(-(40 * Q) ** 2 / 3) + 0.1


def _file(folder, name, slit_length=0.0):
    path = folder / name
    create_nxcansas_file(path, Q, I, error=0.05 * I, sample_name=name[:-3])
    if slit_length:
        append_dql(path, slit_length)
    return path


def _avg(files, out):
    from pyirena.batch.manipulate import average_data
    return average_data([str(f) for f in files], output_folder=str(out),
                        verbose=False)


@pytest.mark.parametrize("order", [("pin", "smr"), ("smr", "pin")])
def test_batch_refuses_mixed_geometry_in_either_order(tmp_path, order):
    files = {"pin": _file(tmp_path, "pin.h5"), "smr": _file(tmp_path, "smr.h5", 0.02)}
    res = _avg([files[k] for k in order], tmp_path / "out")
    assert res is not None and res["success"] is False
    assert "slit" in res["message"]
    assert not (tmp_path / "out").exists() or not any((tmp_path / "out").iterdir())


@pytest.mark.parametrize("order", [("a", "b"), ("b", "a")])
def test_batch_refuses_different_slit_lengths(tmp_path, order):
    files = {"a": _file(tmp_path, "a.h5", 0.02), "b": _file(tmp_path, "b.h5", 0.03)}
    res = _avg([files[k] for k in order], tmp_path / "out")
    assert res["success"] is False


@pytest.mark.parametrize("slit_length", [0.0, 0.02])
def test_batch_equal_geometry_keeps_it(tmp_path, slit_length):
    files = [_file(tmp_path, "a.h5", slit_length), _file(tmp_path, "b.h5", slit_length)]
    res = _avg(files, tmp_path / "out")
    assert res["success"], res["message"]
    out = res["output_file"]
    back = readGenericNXcanSAS(str(out.parent), out.name)
    assert float(back.get("slit_length") or 0.0) == pytest.approx(slit_length)


def test_core_average_checks_and_records_slit():
    ds = [(Q, I, 0.05 * I, None)] * 2
    with pytest.raises(ValueError, match="slit"):
        DataManipulation.average(ds, slit=[(False, 0.0), (True, 0.02)])
    res = DataManipulation.average(ds, slit=[(True, 0.02), (True, 0.02)])
    assert res.metadata["is_slit_smeared"] is True
    assert res.metadata["slit_length"] == pytest.approx(0.02)
    # Without slit information the old call still works.
    assert "slit_length" not in DataManipulation.average(ds).metadata
