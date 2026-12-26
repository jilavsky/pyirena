"""Data Selector results table: one column definition per tool (26-12-2026).

Each loader module defines ``results_table``; ``io.results_table.tabulate``
puts them side by side. Checked on the stored results in testData/Scripting.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from pyirena.io.results_table import TABLE_TOOLS, format_cell, tabulate

S = Path(__file__).resolve().parents[1] / "testData" / "Scripting"
FILES = ["Carbon_CE_1400.h5", "Modeling_PP15.h5", "SimpleFits_Porod.h5",
         "SizeDis_PP15.h5", "UnifiedFit_PP15.h5", "WAXS_Al_7075.hdf"]


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    if not all((S / f).is_file() for f in FILES):
        pytest.skip("testData/Scripting not present")
    d = tmp_path_factory.mktemp("tab")
    out = []
    for f in FILES:
        shutil.copy(S / f, d / f)
        out.append(str(d / f))
    (d / "notes.txt").write_text("not a data file")
    out.append(str(d / "notes.txt"))
    return out


def test_every_tool_gives_aligned_rows(files):
    headers, rows = tabulate(files, [key for key, _, _ in TABLE_TOOLS])
    assert headers[0] == "filename" and len(headers) == len(set(headers))
    assert [r[0] for r in rows] == [Path(f).name for f in files]
    assert all(len(r) == len(headers) for r in rows)
    col = dict((h, i) for i, h in enumerate(headers))
    by_name = {r[0]: r for r in rows}
    # Each tool's columns are filled only for the file holding its result.
    assert by_name["UnifiedFit_PP15.h5"][col["UF_chi2"]] is not None
    assert by_name["SizeDis_PP15.h5"][col["SD_volume_fraction"]] is not None
    assert by_name["SimpleFits_Porod.h5"][col["SF_model"]] is not None
    assert by_name["WAXS_Al_7075.hdf"][col["WP_n_peaks"]] >= 1
    assert by_name["Modeling_PP15.h5"][col["MOD_n_pops"]] >= 1
    assert by_name["Carbon_CE_1400.h5"][col["CF_chi2"]] is not None
    assert all(c is None for c in by_name["notes.txt"][1:])
    assert by_name["SizeDis_PP15.h5"][col["UF_chi2"]] is None


def test_values_match_the_loader(files):
    from pyirena.io.nxcansas_unified import load_unified_fit_results

    headers, rows = tabulate(files, ["unified_fit"])
    uf = load_unified_fit_results(Path(files[FILES.index("UnifiedFit_PP15.h5")]))
    row = rows[FILES.index("UnifiedFit_PP15.h5")]
    assert row[headers.index("UF_chi2")] == format_cell(uf["chi_squared"])
    assert row[headers.index("L1_Rg")] == format_cell(uf["levels"][0]["Rg"])


def test_table_order_is_the_registry_order(files):
    h1, _ = tabulate(files, ["sizes", "unified_fit"])
    h2, _ = tabulate(files, ["unified_fit", "sizes"])
    assert h1 == h2 and h1.index("UF_chi2") < h1.index("SD_chi2")


def test_format_cell():
    import numpy as np

    assert format_cell(1.23456789) == 1.23457
    assert format_cell(float("nan")) is None and format_cell(np.inf) is None
    assert format_cell(np.float64(2.0)) == 2.0 and format_cell("x") == "x"
    assert format_cell(3) == 3 and format_cell(True) is True
