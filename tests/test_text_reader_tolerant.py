"""Text reader: layout found from the data lines, Q sorted, nothing silent.

Year-end review 2026, finding 43. The delimiter and the first data line used
to come from the first uncommented line, so a header with a comma made a
whitespace file comma-separated (rejected), and a header line that happened
to parse as numbers became the first data point. Decimal commas, semicolons,
a trailing text line and Fortran exponents were rejected, and Q was kept in
file order.
"""

from pathlib import Path

import numpy as np
import pytest

from pyirena.io.hdf5 import readTextFile

Q2 = [0.01, 0.02]
I2 = [100.0, 50.0]
E2 = [1.0, 0.5]


def _read(tmp_path, name, text, **kw):
    (tmp_path / name).write_text(text, encoding="utf-8", newline="")
    return readTextFile(str(tmp_path), name, **kw)


def _assert_two_rows(d, I=I2):
    assert d is not None
    np.testing.assert_array_equal(d["Q"], Q2)
    np.testing.assert_array_equal(d["Intensity"], I)
    np.testing.assert_array_equal(d["Error"], E2)


@pytest.mark.parametrize("name,text", [
    ("semi.csv", "0.01;100;1\n0.02;50;0.5\n"),
    ("hdr_comma.dat", "Sample: A, B\nQ I E\n0.01 100 1\n0.02 50 0.5\n"),
    ("hdr_comma2.dat", "# c\nQ, I, dI\n0.01 100 1\n0.02 50 0.5\n"),
    ("hdr_num.dat", "2 columns follow\n0.01 100 1\n0.02 50 0.5\n"),
    ("hdr_date.dat", "2024 03 01\n0.01 100 1\n0.02 50 0.5\n"),
    ("fortranD.dat", "1.0D-02 1.0D+02 1.0D+00\n2.0D-02 5.0D+01 5.0D-01\n"),
    ("trailer.dat", "0.01 100 1\n0.02 50 0.5\nEnd of data\n"),
    ("trailcomma.csv", "0.01,100,1,\n0.02,50,0.5,\n"),
    ("thick.dat", "1.5 mm thickness\n0.01 100 1\n0.02 50 0.5\n"),
])
def test_layouts_that_used_to_fail_or_mislead(tmp_path, name, text):
    _assert_two_rows(_read(tmp_path, name, text))


@pytest.mark.parametrize("sep", [" ", "\t", ";"])
def test_decimal_comma(tmp_path, sep):
    text = sep.join(["0,01", "100,5", "1,0"]) + "\n" + sep.join(["0,02", "50,5", "0,5"]) + "\n"
    _assert_two_rows(_read(tmp_path, "dc.txt", text), I=[100.5, 50.5])


def test_comma_pair_is_two_columns_not_a_decimal(tmp_path):
    d = _read(tmp_path, "pair.csv", "1,5\n2,5\n3,5\n")
    np.testing.assert_array_equal(d["Q"], [1, 2, 3])
    np.testing.assert_array_equal(d["Intensity"], [5, 5, 5])


def test_header_lines_are_counted(tmp_path):
    d = _read(tmp_path, "h.dat", "Sample: A, B\nQ I E\n0.01 100 1\n0.02 50 0.5\nEnd\n")
    assert d["layout"] == "whitespace"
    assert d["n_header_lines"] == 2
    assert d["n_trailer_lines"] == 1


@pytest.mark.parametrize("text", [
    "0.01 10 1\n0.02 20\n0.03 30 1\n",                  # ragged
    "0.01 10 1\nsome text\n0.02 20 0.5\n",              # text between data
    "0.01 10 1\n0.02 20 0.5\n0,03 30 1\n",              # mixed decimal marks
])
def test_ambiguous_files_are_still_refused(tmp_path, text):
    assert _read(tmp_path, "bad.dat", text) is None


def test_descending_q_is_sorted_with_its_columns(tmp_path):
    d = _read(tmp_path, "desc.dat", "0.03 10 1 0.003\n0.02 50 0.5 0.002\n0.01 100 2 0.001\n")
    np.testing.assert_array_equal(d["Q"], [0.01, 0.02, 0.03])
    np.testing.assert_array_equal(d["Intensity"], [100, 50, 10])
    np.testing.assert_array_equal(d["Error"], [2, 0.5, 1])
    np.testing.assert_array_equal(d["dQ"], [0.001, 0.002, 0.003])
    assert d["was_sorted"] is True


def test_repeated_q_is_kept_and_counted(tmp_path):
    d = _read(tmp_path, "dup.dat", "0.01 10 1\n0.01 50 0.5\n0.02 100 1\n")
    np.testing.assert_array_equal(d["Q"], [0.01, 0.01, 0.02])
    np.testing.assert_array_equal(d["Intensity"], [10, 50, 100])   # file order kept
    assert d["n_duplicate_q"] == 1
    assert d["was_sorted"] is False


@pytest.mark.parametrize("fmt,sep,header", [
    ("%.10g", " ", "# Q I dI dQ\n"),
    ("%.6e", ",", "Q,I,dI,dQ\n"),
    ("%.17g", "\t", ""),
])
def test_well_formed_file_reads_exactly_as_loadtxt(tmp_path, fmt, sep, header):
    """Regression: ordinary sorted files give the arrays the old reader gave
    (np.loadtxt on the data lines), bit for bit."""
    rng = np.random.default_rng(3)
    q = np.geomspace(1e-3, 0.5, 300)
    data = np.c_[q, 1e3 * q ** -2.5 * (1 + 0.01 * rng.standard_normal(q.size)),
                 0.03 * q ** -2.5, q * 0.01]
    body = "\n".join(sep.join(fmt % v for v in row) for row in data) + "\n"
    d = _read(tmp_path, "wf.dat", header + body)
    ref = np.loadtxt(body.splitlines(), delimiter=None if sep in (" ", "\t") else sep)
    for col, key in enumerate(("Q", "Intensity", "Error", "dQ")):
        assert np.array_equal(d[key], ref[:, col]), key
    assert d["was_sorted"] is False and d["n_duplicate_q"] == 0


def test_conversion_note_records_what_reading_did(tmp_path):
    import h5py

    from pyirena.io.text_import import ensure_nxcansas_sibling
    src = tmp_path / "s.dat"
    src.write_text("Sample: A, B\n0.03 10 1\n0.01 100 1\n0.01 90 1\n0.02 50 0.5\nEnd\n",
                   encoding="utf-8")
    out = ensure_nxcansas_sibling(src)
    with h5py.File(out, "r") as f:
        notes = []
        f.visititems(lambda n, o: notes.append(o[()]) if n.endswith("conversion_notes")
                     else None)
    text = notes[0].decode() if isinstance(notes[0], bytes) else str(notes[0])
    assert "Header lines skipped: 1" in text
    assert "Trailing text lines skipped: 1" in text
    assert "Rows sorted to increasing Q" in text
    assert "Rows repeating a Q value: 1" in text


def test_subtract_descending_and_mixed_order_files(tmp_path):
    """Subtracting text files works whatever order their Q is in."""
    from pyirena.batch.manipulate import manipulate_data
    from pyirena.io.hdf5 import readGenericNXcanSAS
    from pyirena.io.text_import import ensure_nxcansas_sibling

    q = np.geomspace(0.002, 0.3, 200)
    qb = np.geomspace(0.0015, 0.35, 150)
    np.savetxt(tmp_path / "s_desc.dat", np.c_[q, 100 / q, 3 / q][::-1])
    np.savetxt(tmp_path / "b_desc.dat", np.c_[qb, 10 / qb, 0.3 / qb][::-1])
    np.savetxt(tmp_path / "b_asc.dat", np.c_[qb, 10 / qb, 0.3 / qb])
    hs = ensure_nxcansas_sibling(tmp_path / "s_desc.dat")
    for buf in ("b_desc.dat", "b_asc.dat"):
        hb = ensure_nxcansas_sibling(tmp_path / buf)
        r = manipulate_data(hs, "subtract", {}, buffer_file=hb,
                            output_folder=tmp_path / f"out_{buf}", verbose=False)
        assert r and r.get("success"), r
        o = Path(r["output_file"])
        x = readGenericNXcanSAS(str(o.parent), o.name)
        assert np.all(np.diff(x["Q"]) > 0)
        np.testing.assert_allclose(np.interp(0.01, x["Q"], x["Intensity"]), 9000, rtol=1e-3)
