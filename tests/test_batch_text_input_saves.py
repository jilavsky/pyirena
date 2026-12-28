"""Batch saves where it read the data, for every tool and every extension.

Year-end review 2026, finding 42. Simple Fits, WAXS and Modeling gated the
save on the *caller's* file extension, although the data had been read from
the converted NXcanSAS sibling. A ``.dat`` file fitted with all three returned
success three times and the sibling held only the Unified result; ``.nxs``
input (Simple Fits) and ``.hdf`` input (Modeling) were skipped the same way.
``.csv`` — opened by the GUI — was handed to the HDF5 reader and rejected.
"""

from __future__ import annotations

import json
import logging

import numpy as np
import pytest

from pyirena.io.h5open import open_h5
from pyirena.io.nxcansas_unified import create_nxcansas_file


def _peak_curve():
    rng = np.random.default_rng(5)
    q = np.linspace(1.0, 3.0, 400)
    I0 = 5 + 2 * q + 100 * np.exp(-0.5 * ((q - 1.5) / 0.02) ** 2)
    e = np.sqrt(I0) * 0.3
    return q, I0 + rng.normal(0, e), e


def _guinier_curve():
    rng = np.random.default_rng(2)
    q = np.geomspace(0.002, 0.1, 120)
    I0 = 50 * np.exp(-(q * 40.0) ** 2 / 3)
    e = 0.02 * I0 + 1e-6
    return q, I0 + rng.normal(0, e), e


_HEADER = {"_pyirena_config": {"version": "1.3.1"}}

_WAXS = {"bg_shape": "Linear", "peaks": [],
         "peak_find": {"prominence": 0.3, "min_fwhm": 0.005, "max_fwhm": 0.3,
                       "min_distance": 0.05},
         "q_min": 1.0, "q_max": 3.0}
_MODELING = {"populations": [{"pop_type": "size_dist", "enabled": True}]}
_SIMPLE = {"model": "Guinier", "q_min": 0.002, "q_max": 0.03}


def _groups(path):
    with open_h5(path, "r") as h:
        return set(h["entry"].keys())


def _write_cfg(tmp_path, name, sections):
    cfg = dict(_HEADER, **sections)
    p = tmp_path / name
    p.write_text(json.dumps(cfg), encoding="utf-8")
    return p


def test_text_extension_table_includes_csv():
    from pyirena.core.file_types import TEXT_EXTENSIONS, is_text_data_file

    assert ".csv" in TEXT_EXTENSIONS
    for name in ("a.dat", "a.TXT", "a.csv"):
        assert is_text_data_file(name)
    for name in ("a.h5", "a.nxs", "a.hdf"):
        assert not is_text_data_file(name)


@pytest.mark.parametrize("tool", ["waxs_peakfit", "modeling", "simple_fits"])
def test_dat_input_result_lands_in_sibling(tmp_path, tool):
    from pyirena import batch

    if tool == "simple_fits":
        q, I, e = _guinier_curve()
        section = _SIMPLE
    else:
        q, I, e = _peak_curve()
        section = _WAXS if tool == "waxs_peakfit" else _MODELING
    dat = tmp_path / "b1.dat"
    np.savetxt(dat, np.c_[q, I, e])
    cfg = _write_cfg(tmp_path, "cfg.json", {tool: section})

    runner = {"waxs_peakfit": batch.fit_waxs, "modeling": batch.fit_modeling,
              "simple_fits": batch.fit_simple_from_config}[tool]
    res = runner(dat, cfg)
    assert res is not None and res.get("success"), res
    out = res.get("output_file")
    assert out is not None, "a requested save must report the file it wrote"
    group = {"waxs_peakfit": "waxs_peakfit_results", "modeling": "modeling_results",
             "simple_fits": "simple_fit_results"}[tool]
    assert group in _groups(out)
    assert str(out).endswith(".h5")


def test_pipeline_dat_saves_every_tool(tmp_path):
    from pyirena import batch

    q, I, e = _peak_curve()
    dat = tmp_path / "b1.dat"
    np.savetxt(dat, np.c_[q, I, e])
    cfg = _write_cfg(tmp_path, "cfg.json", {
        "waxs_peakfit": _WAXS, "modeling": _MODELING,
        "unified_fit": {"num_levels": 1,
                        "levels": [{"G": 100, "Rg": 2, "B": 1, "P": 4, "fit_G": True}]},
    })
    r = batch.fit_pyirena(dat, cfg)
    outs = {t: x.get("output_file") for t, x in r["results"].items()}
    assert all(outs.values()), outs
    assert len({str(o) for o in outs.values()}) == 1
    groups = _groups(next(iter(outs.values())))
    assert {"unified_fit_results", "waxs_peakfit_results", "modeling_results"} <= groups


def test_csv_input_is_read_as_text(tmp_path):
    from pyirena import batch

    q, I, e = _guinier_curve()
    csv = tmp_path / "g.csv"
    np.savetxt(csv, np.c_[q, I, e], delimiter=",")
    cfg = _write_cfg(tmp_path, "cfg.json", {"simple_fits": _SIMPLE})
    res = batch.fit_simple_from_config(csv, cfg)
    assert res.get("success"), res
    assert "simple_fit_results" in _groups(res["output_file"])


@pytest.mark.parametrize("ext,tool", [(".nxs", "simple_fits"), (".hdf", "modeling"),
                                      (".nxs", "waxs_peakfit")])
def test_hdf5_input_with_other_extensions_is_saved(tmp_path, ext, tool):
    from pyirena import batch

    if tool == "simple_fits":
        q, I, e = _guinier_curve()
        section = _SIMPLE
    else:
        q, I, e = _peak_curve()
        section = _WAXS if tool == "waxs_peakfit" else _MODELING
    f = tmp_path / f"data{ext}"
    create_nxcansas_file(f, q, I, e, sample_name="data")
    cfg = _write_cfg(tmp_path, "cfg.json", {tool: section})
    runner = {"waxs_peakfit": batch.fit_waxs, "modeling": batch.fit_modeling,
              "simple_fits": batch.fit_simple_from_config}[tool]
    res = runner(f, cfg)
    assert res.get("success"), res
    group = {"waxs_peakfit": "waxs_peakfit_results", "modeling": "modeling_results",
             "simple_fits": "simple_fit_results"}[tool]
    assert group in _groups(f)
    assert str(res["output_file"]) == str(f)


def test_save_to_nexus_false_writes_nothing(tmp_path):
    from pyirena import batch

    q, I, e = _guinier_curve()
    f = tmp_path / "g.h5"
    create_nxcansas_file(f, q, I, e, sample_name="g")
    cfg = _write_cfg(tmp_path, "cfg.json", {"simple_fits": _SIMPLE})
    res = batch.fit_simple_from_config(f, cfg, save_to_nexus=False)
    assert res.get("success")
    assert res["output_file"] is None
    assert "simple_fit_results" not in _groups(f)


def test_carbon_reports_output_file(tmp_path):
    from pyirena import batch
    from pyirena.core.carbon_fit import CarbonFitModel

    rng = np.random.default_rng(3)
    q = np.geomspace(0.01, 1.0, 150)
    I0 = 1e-3 * q ** -4 + 0.5
    e = 0.03 * I0
    f = tmp_path / "c.dat"
    np.savetxt(f, np.c_[q, I0 + rng.normal(0, e), e])
    cfg = _write_cfg(tmp_path, "cfg.json", {"carbon_fit": CarbonFitModel().to_dict()})
    logging.disable(logging.CRITICAL)
    try:
        res = batch.fit_carbon(f, cfg)
    finally:
        logging.disable(logging.NOTSET)
    assert "output_file" in res
    if res.get("success"):
        assert res["output_file"] is not None
        assert "carbon_fit_results" in _groups(res["output_file"])
