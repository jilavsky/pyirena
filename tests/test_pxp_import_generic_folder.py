"""Igor experiment import: one curve, one file; no error wave; cleaning.

Year-end review 2026, finding 44, and the "converted from" marker bullet of
finding 45. A folder of generic q/r/s waves outside a technique root was
written three times (USAXS, SAXS and WAXS, all "ok"); a folder with no error
wave was skipped; NaN intensities were written as they were. Merged and
manipulated outputs inherited the source's text-conversion marker.
"""

from pathlib import Path

import h5py
import numpy as np
import pytest

from pyirena.io.h5xp_writer import _write_wave, create_h5xp
from pyirena.io.hdf5 import readGenericNXcanSAS
from pyirena.io.pxp_to_nexus import extract_h5xp_to_nexus

Q = np.geomspace(0.001, 0.2, 50)
I = 10 * np.exp(-(40 * Q) ** 2 / 3) + 0.1
E = 0.05 * I


def _folder(f, path, waves, note=""):
    g = f.require_group(f"Packed Data/{path}")
    for name, arr in waves:
        _write_wave(g, name, arr, note)


@pytest.fixture
def experiment(tmp_path):
    path = tmp_path / "x.h5xp"
    I_bad = I.copy()
    I_bad[3] = np.nan
    I_bad[5] = -1.0
    with create_h5xp(path, overwrite=True) as f:
        _folder(f, "MySample", [("q_MySample", Q), ("r_MySample", I), ("s_MySample", E)])
        _folder(f, "ImportedData/S2", [("q_S2", Q), ("r_S2", 2 * I), ("s_S2", 2 * E)])
        _folder(f, "SAXS/NoErr", [("q_NoErr", Q), ("r_NoErr", I)])
        _folder(f, "USAXS/S3", [("DSM_Qvec", Q), ("DSM_Int", I_bad), ("DSM_Error", E)],
                "SlitLength=0.03;")
        # Per-sample folder with a USAXS curve and a generic curve side by side.
        _folder(f, "Mixed", [("DSM_Qvec", Q), ("DSM_Int", 3 * I), ("DSM_Error", E),
                             ("q_Mixed", Q), ("r_Mixed", 4 * I), ("s_Mixed", E)])
    return path


def _rows(result):
    return {(f.source_path, f.technique): f for f in result.files}


def test_generic_root_folder_is_written_once_as_saxs(experiment, tmp_path):
    r = extract_h5xp_to_nexus(experiment, tmp_path / "out")
    rows = _rows(r)
    for src in ("root:MySample", "root:ImportedData:S2"):
        techs = [t for (s, t), f in rows.items() if s == src and f.status == "ok"]
        assert techs == ["SAXS"], (src, techs)
    assert not (tmp_path / "out" / "USAXS" / "MySample.h5").exists()
    assert not (tmp_path / "out" / "WAXS").exists()


def test_per_sample_folder_keeps_usaxs_and_generic_curves_apart(experiment, tmp_path):
    r = extract_h5xp_to_nexus(experiment, tmp_path / "out")
    ok = {t: f for (s, t), f in _rows(r).items() if s == "root:Mixed" and f.status == "ok"}
    assert set(ok) == {"SAXS", "USAXS"}
    us = readGenericNXcanSAS(str(ok["USAXS"].output_path.parent), ok["USAXS"].output_path.name)
    sx = readGenericNXcanSAS(str(ok["SAXS"].output_path.parent), ok["SAXS"].output_path.name)
    np.testing.assert_allclose(us["Intensity"], 3 * I)
    np.testing.assert_allclose(sx["Intensity"], 4 * I)


def test_technique_filter_does_not_move_a_generic_curve(experiment, tmp_path):
    r = extract_h5xp_to_nexus(experiment, tmp_path / "out", techniques=["USAXS"])
    written = {(f.source_path, f.technique) for f in r.files if f.status == "ok"}
    assert ("root:MySample", "USAXS") not in written
    assert ("root:USAXS:S3", "USAXS") in written
    # A curve left out by the filter is not reported as unrecognised.
    assert not any(f.source_path == "root:MySample" for f in r.files)


def test_folder_without_error_wave_is_imported_with_generated_sigma(experiment, tmp_path):
    r = extract_h5xp_to_nexus(experiment, tmp_path / "out", error_fraction=0.07)
    row = _rows(r)[("root:SAXS:NoErr", "SAXS")]
    assert row.status == "ok"
    assert "No error wave" in row.message
    d = readGenericNXcanSAS(str(row.output_path.parent), row.output_path.name)
    np.testing.assert_allclose(d["Error"], 0.07 * I)
    with h5py.File(row.output_path, "r") as f:
        found = []
        f.visititems(lambda n, o: found.append(n) if n.endswith("conversion_notes") else None)
    assert found, "the generated uncertainties must be recorded in the file"


def test_nan_dropped_negative_kept(experiment, tmp_path):
    r = extract_h5xp_to_nexus(experiment, tmp_path / "out")
    row = _rows(r)[("root:USAXS:S3", "USAXS")]
    assert row.status == "ok"
    d = readGenericNXcanSAS(str(row.output_path.parent), row.output_path.name)
    assert len(d["Q"]) == len(Q) - 1
    assert np.all(np.isfinite(d["Intensity"]))
    assert np.any(d["Intensity"] < 0), "background-subtracted negatives are real data"
    assert "dropped" in row.message


def test_igor_to_nexus_passes_the_fraction(experiment, tmp_path):
    from pyirena.batch.convert import igor_to_nexus
    res = igor_to_nexus(experiment, tmp_path / "out", error_fraction=0.2)
    out = next(f["output"] for f in res["files"] if f["source"] == "root:SAXS:NoErr")
    d = readGenericNXcanSAS(str(Path(out).parent), Path(out).name)
    np.testing.assert_allclose(d["Error"], 0.2 * I)


# ── Finding 45: copies do not inherit the text-conversion marker ──────────

def test_copied_output_drops_the_text_conversion_marker(tmp_path):
    from pyirena.io import text_import
    from pyirena.io._nxcansas_common import TEXT_CONVERSION_ATTRS, copy_and_strip_results

    assert set(TEXT_CONVERSION_ATTRS) == {
        text_import._PROVENANCE_ATTR, text_import._Q_UNIT_ATTR,
        text_import._ERROR_FRACTION_ATTR, text_import._N_SYNTHESIZED_ATTR}

    src = tmp_path / "s.dat"
    np.savetxt(src, np.c_[Q, I, E])
    h5 = text_import.ensure_nxcansas_sibling(src)
    with h5py.File(h5, "r") as f:
        assert text_import._PROVENANCE_ATTR in f.attrs
    dst = tmp_path / "s_sub.h5"
    copy_and_strip_results(h5, dst)
    with h5py.File(dst, "r") as f:
        assert not any(a in f.attrs for a in TEXT_CONVERSION_ATTRS)
    # The source conversion is untouched.
    assert text_import._converted_from(h5) == "s.dat"


def test_manipulated_output_is_not_owned_by_the_text_file(tmp_path):
    from pyirena.batch.manipulate import manipulate_data
    from pyirena.io import text_import

    src = tmp_path / "s.dat"
    np.savetxt(src, np.c_[Q, I, E])
    h5 = text_import.ensure_nxcansas_sibling(src)
    r = manipulate_data(h5, "scale", {"scale_I": 2.0}, output_folder=tmp_path / "o",
                        verbose=False)
    assert r and r.get("success"), r
    assert text_import._converted_from(Path(r["output_file"])) is None
