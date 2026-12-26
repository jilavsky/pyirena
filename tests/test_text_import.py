"""Tests for pyirena.io.text_import — clean_sas_arrays and ensure_nxcansas_sibling."""

import time
from pathlib import Path

import numpy as np
import pytest

from pyirena.io.text_import import (
    _PROVENANCE_ATTR,
    clean_sas_arrays,
    converted_sibling_path,
    ensure_nxcansas_sibling,
)

# ── clean_sas_arrays ──────────────────────────────────────────────────────────

class TestCleanSasArrays:

    def test_all_clean_passthrough(self):
        Q = np.array([0.01, 0.02, 0.03])
        I = np.array([100.0, 50.0, 10.0])
        E = np.array([5.0, 2.5, 0.5])
        Qc, Ic, Ec, dQc, report = clean_sas_arrays(Q, I, E)
        np.testing.assert_array_equal(Qc, Q)
        np.testing.assert_array_equal(Ic, I)
        np.testing.assert_array_equal(Ec, E)
        assert dQc is None
        assert report['n_kept'] == 3
        assert report['n_q_removed'] == 0
        assert report['n_i_removed'] == 0
        assert report['n_e_synthesized'] == 0

    def test_q_zero_removed(self):
        Q = np.array([0.0, 0.01, 0.02])
        I = np.array([1.0, 100.0, 50.0])
        E = np.array([0.05, 5.0, 2.5])
        Qc, Ic, Ec, _, report = clean_sas_arrays(Q, I, E)
        assert len(Qc) == 2
        assert report['n_q_removed'] == 1
        assert report['n_i_removed'] == 0

    def test_q_negative_removed(self):
        Q = np.array([-0.01, 0.01, 0.02])
        I = np.array([1.0, 100.0, 50.0])
        Qc, Ic, Ec, _, report = clean_sas_arrays(Q, I, None)
        assert len(Qc) == 2
        assert report['n_q_removed'] == 1

    def test_beamstop_zeros_removed(self):
        Q = np.array([0.01, 0.02, 0.03, 0.04])
        I = np.array([0.0, 0.0, 50.0, 10.0])  # first two are beamstop zeros
        E = np.array([0.0, 0.0, 2.5, 0.5])
        Qc, Ic, Ec, _, report = clean_sas_arrays(Q, I, E)
        assert len(Qc) == 2
        assert report['n_i_removed'] == 2
        assert np.all(Ic > 0)

    def test_negative_intensity_removed(self):
        Q = np.array([0.01, 0.02, 0.03])
        I = np.array([-1.0, 50.0, 10.0])
        Qc, Ic, _, _, report = clean_sas_arrays(Q, I, None)
        assert len(Qc) == 2
        assert report['n_i_removed'] == 1

    def test_nan_intensity_removed(self):
        Q = np.array([0.01, 0.02, 0.03])
        I = np.array([np.nan, 50.0, 10.0])
        Qc, Ic, _, _, report = clean_sas_arrays(Q, I, None)
        assert len(Qc) == 2

    def test_zero_error_synthesized(self):
        Q = np.array([0.01, 0.02, 0.03])
        I = np.array([100.0, 50.0, 10.0])
        E = np.array([0.0, 2.5, 0.5])  # first error is zero
        Qc, Ic, Ec, _, report = clean_sas_arrays(Q, I, E, error_fraction=0.05)
        assert report['n_e_synthesized'] == 1
        assert Ec[0] == pytest.approx(100.0 * 0.05)
        assert Ec[1] == pytest.approx(2.5)

    def test_no_error_column_all_synthesized(self):
        Q = np.array([0.01, 0.02, 0.03])
        I = np.array([100.0, 50.0, 10.0])
        Qc, Ic, Ec, _, report = clean_sas_arrays(Q, I, None, error_fraction=0.1)
        assert report['n_e_synthesized'] == 3
        np.testing.assert_allclose(Ec, Ic * 0.1)

    def test_dq_aligned(self):
        Q  = np.array([0.0, 0.01, 0.02, 0.03])  # first point removed (Q=0)
        I  = np.array([1.0, 100.0, 50.0, 10.0])
        E  = np.array([0.05, 5.0, 2.5, 0.5])
        dQ = np.array([0.001, 0.001, 0.002, 0.003])
        Qc, Ic, Ec, dQc, report = clean_sas_arrays(Q, I, E, dQ)
        assert len(dQc) == 3
        np.testing.assert_array_equal(dQc, dQ[1:])

    def test_dq_none_when_length_mismatch(self):
        Q  = np.array([0.01, 0.02])
        I  = np.array([100.0, 50.0])
        dQ = np.array([0.001])  # wrong length
        _, _, _, dQc, _ = clean_sas_arrays(Q, I, None, dQ)
        assert dQc is None

    def test_report_keys(self):
        Q = np.array([0.01, 0.02])
        I = np.array([100.0, 50.0])
        _, _, _, _, report = clean_sas_arrays(Q, I, None)
        for key in ('n_original', 'n_kept', 'n_q_removed', 'n_i_removed',
                    'n_e_synthesized', 'error_fraction'):
            assert key in report


# ── converted_sibling_path ────────────────────────────────────────────────────

class TestConvertedSiblingPath:

    def test_dat_to_h5(self):
        p = Path('/tmp/mydata.dat')
        assert converted_sibling_path(p) == Path('/tmp/mydata.h5')

    def test_txt_to_h5(self):
        p = Path('/some/folder/sample_123.txt')
        assert converted_sibling_path(p) == Path('/some/folder/sample_123.h5')

    def test_csv_to_h5(self):
        p = Path('/some/folder/sample_123.csv')
        assert converted_sibling_path(p) == Path('/some/folder/sample_123.h5')


# ── ensure_nxcansas_sibling ───────────────────────────────────────────────────

def _write_text_file(path: Path, rows=None):
    """Write a minimal 3-column SAS text file."""
    if rows is None:
        rows = [
            (0.01, 100.0, 5.0),
            (0.02, 80.0,  4.0),
            (0.05, 30.0,  1.5),
            (0.10, 10.0,  0.5),
        ]
    with open(path, 'w', encoding='utf-8') as f:
        f.write("# Q I dI\n")
        for q, i, e in rows:
            f.write(f"{q}  {i}  {e}\n")


class TestEnsureNxcanSASSibling:

    def test_creates_valid_h5(self, tmp_path):
        txt = tmp_path / 'sample.dat'
        _write_text_file(txt)
        h5 = ensure_nxcansas_sibling(txt)
        assert h5.exists()
        assert h5.suffix == '.h5'
        assert h5.stem == 'sample'

    def test_sibling_is_full_nxcansas(self, tmp_path):
        """The created file must have both sasdata and the provenance marker."""
        import h5py
        txt = tmp_path / 'sample.dat'
        _write_text_file(txt)
        h5 = ensure_nxcansas_sibling(txt)
        with h5py.File(h5, 'r') as f:
            # Provenance marker
            assert _PROVENANCE_ATTR in f.attrs
            # Must contain a Q array somewhere (sasdata or subentry)
            # Walk to find 'I' dataset
            found_intensity = []
            def _visit(name, obj):
                if hasattr(obj, 'shape') and name.endswith('/I'):
                    found_intensity.append(name)
            f.visititems(_visit)
            assert found_intensity, "No 'I' dataset found in HDF5"

    def test_cleans_beamstop_zeros(self, tmp_path):
        """I=0 rows must be removed from the converted file."""
        import h5py
        txt = tmp_path / 'sample.dat'
        _write_text_file(txt, rows=[
            (0.0,  1.0,  0.05),   # Q=0  → removed
            (0.01, 0.0,  0.0),    # I=0  → removed
            (0.02, 80.0, 4.0),
            (0.05, 30.0, 1.5),
        ])
        h5 = ensure_nxcansas_sibling(txt)
        with h5py.File(h5, 'r') as f:
            # Find the Q dataset
            q_data = None
            def _find_q(name, obj):
                nonlocal q_data
                if hasattr(obj, 'shape') and name.endswith('/Q'):
                    q_data = obj[()]
            f.visititems(_find_q)
        assert q_data is not None
        assert len(q_data) == 2          # only the 2 clean rows
        assert np.all(q_data > 0)

    def test_mtime_cache(self, tmp_path):
        """Second call reuses the sibling without rewriting it."""
        txt = tmp_path / 'sample.dat'
        _write_text_file(txt)
        h5 = ensure_nxcansas_sibling(txt)
        mtime1 = h5.stat().st_mtime
        time.sleep(0.05)
        h5b = ensure_nxcansas_sibling(txt)
        mtime2 = h5b.stat().st_mtime
        assert mtime1 == mtime2   # not re-written

    def test_force_reconverts(self, tmp_path):
        """force=True must rewrite even when the sibling is newer."""
        txt = tmp_path / 'sample.dat'
        _write_text_file(txt)
        h5 = ensure_nxcansas_sibling(txt)
        mtime1 = h5.stat().st_mtime
        time.sleep(0.05)
        h5b = ensure_nxcansas_sibling(txt, force=True)
        mtime2 = h5b.stat().st_mtime
        assert mtime2 > mtime1

    def test_q_unit_converts_and_records_provenance(self, tmp_path):
        """q_unit='1/nm' scales Q by 0.1 and is recorded in provenance."""
        import h5py
        txt = tmp_path / 'sample.dat'
        _write_text_file(txt, rows=[(1.0, 100.0, 5.0), (2.0, 50.0, 2.5)])
        h5 = ensure_nxcansas_sibling(txt, q_unit='1/nm')
        with h5py.File(h5, 'r') as f:
            assert f.attrs['pyirena_q_unit'] == '1/nm'
            q_data = None
            def _find_q(name, obj):
                nonlocal q_data
                if hasattr(obj, 'shape') and name.endswith('/Q'):
                    q_data = obj[()]
            f.visititems(_find_q)
        np.testing.assert_allclose(sorted(q_data), [0.1, 0.2])

    def test_q_unit_change_invalidates_cache(self, tmp_path):
        """Changing q_unit on an unmodified source file must force reconversion,
        not silently reuse a sibling converted with the previous unit."""
        import h5py
        txt = tmp_path / 'sample.dat'
        _write_text_file(txt, rows=[(1.0, 100.0, 5.0), (2.0, 50.0, 2.5)])

        h5_a = ensure_nxcansas_sibling(txt, q_unit='1/A')
        with h5py.File(h5_a, 'r') as f:
            q_data = None
            def _find_q(name, obj):
                nonlocal q_data
                if hasattr(obj, 'shape') and name.endswith('/Q'):
                    q_data = obj[()]
            f.visititems(_find_q)
        np.testing.assert_allclose(sorted(q_data), [1.0, 2.0])

        # Same source file, no mtime change — but a different q_unit must
        # still trigger reconversion rather than reusing the '1/A' sibling.
        h5_nm = ensure_nxcansas_sibling(txt, q_unit='1/nm')
        assert h5_nm == h5_a   # same path (no collision)
        with h5py.File(h5_nm, 'r') as f:
            assert f.attrs['pyirena_q_unit'] == '1/nm'
            q_data = None
            f.visititems(_find_q)
        np.testing.assert_allclose(sorted(q_data), [0.1, 0.2])

    def test_old_sibling_without_q_unit_attr_treated_as_native(self, tmp_path):
        """A sibling from before this feature (no pyirena_q_unit attr) must be
        treated as '1/A' for cache-validity purposes — reused when q_unit='1/A'
        is requested, not spuriously invalidated."""
        import h5py
        txt = tmp_path / 'sample.dat'
        _write_text_file(txt)
        h5 = ensure_nxcansas_sibling(txt)
        with h5py.File(h5, 'a') as f:
            del f.attrs['pyirena_q_unit']
        mtime1 = h5.stat().st_mtime
        time.sleep(0.05)
        h5b = ensure_nxcansas_sibling(txt, q_unit='1/A')
        assert h5b.stat().st_mtime == mtime1   # reused, not regenerated

    def test_collision_guard_uses_fallback(self, tmp_path):
        """If <stem>.h5 is a foreign file, fallback to <stem>_NX.h5."""
        txt = tmp_path / 'sample.dat'
        _write_text_file(txt)
        # Write a foreign HDF5 with the preferred name (no provenance marker)
        import h5py
        foreign = tmp_path / 'sample.h5'
        with h5py.File(foreign, 'w') as f:
            f.attrs['creator'] = 'someone_else'
        h5 = ensure_nxcansas_sibling(txt)
        assert h5.name == 'sample_NX.h5', f"Expected fallback, got {h5.name}"
        assert foreign.exists()   # original untouched
        import h5py
        with h5py.File(foreign, 'r') as f:
            assert f.attrs.get('creator') == 'someone_else'

    def test_raises_on_missing_file(self, tmp_path):
        with pytest.raises(RuntimeError, match="not found"):
            ensure_nxcansas_sibling(tmp_path / 'nonexistent.dat')

    def test_raises_when_no_valid_points(self, tmp_path):
        """All-zero intensities → all removed → RuntimeError."""
        txt = tmp_path / 'bad.dat'
        _write_text_file(txt, rows=[
            (0.01, 0.0, 0.0),
            (0.02, 0.0, 0.0),
        ])
        with pytest.raises(RuntimeError, match="No valid data points"):
            ensure_nxcansas_sibling(txt)

    def test_reads_comma_delimited_csv(self, tmp_path):
        """A comma-separated .csv file (no header) must convert like .dat/.txt."""
        import h5py
        csv = tmp_path / 'sample.csv'
        rows = [
            (0.01, 100.0, 5.0),
            (0.02, 80.0,  4.0),
            (0.05, 30.0,  1.5),
            (0.10, 10.0,  0.5),
        ]
        with open(csv, 'w', encoding='utf-8') as f:
            for q, i, e in rows:
                f.write(f"{q},{i},{e}\n")
        h5 = ensure_nxcansas_sibling(csv)
        assert h5.exists()
        assert h5.stem == 'sample'
        with h5py.File(h5, 'r') as f:
            q_data = None
            def _find_q(name, obj):
                nonlocal q_data
                if hasattr(obj, 'shape') and name.endswith('/Q'):
                    q_data = obj[()]
            f.visititems(_find_q)
        assert q_data is not None
        np.testing.assert_allclose(sorted(q_data), sorted(r[0] for r in rows))

    def test_regression_sibling_has_sasdata_group(self, tmp_path):
        """Regression: the produced file must contain a sasdata group so that
        save_sizes_results (which appends to the file) finds it valid.
        """
        import h5py
        txt = tmp_path / 'sample.dat'
        _write_text_file(txt)
        h5 = ensure_nxcansas_sibling(txt)
        with h5py.File(h5, 'r') as f:
            # Walk the file for any group named 'sasdata'
            sasdata_groups = []
            def _find_sasdata(name, obj):
                if isinstance(obj, h5py.Group) and name.endswith('sasdata'):
                    sasdata_groups.append(name)
            f.visititems(_find_sasdata)
        assert sasdata_groups, (
            "No 'sasdata' group found — the converted file is not a valid "
            "NXcanSAS file and tools will fail to save results into it."
        )


# ── Generated-uncertainty fraction (issue #38) ──────────────────────────────

def _write_two_column(path, n=20):
    with open(path, 'w', encoding='utf-8') as f:
        f.write("# Q I\n")
        for k in range(n):
            q = 0.01 * (k + 1)
            f.write(f"{q}  {100.0 / (k + 1)}\n")


class TestGeneratedErrorFraction:

    def test_sibling_records_fraction_and_count(self, tmp_path):
        from pyirena.io.h5open import open_h5
        from pyirena.io.hdf5 import readGenericNXcanSAS
        txt = tmp_path / 'noerr.dat'
        _write_two_column(txt)
        h5 = ensure_nxcansas_sibling(txt, error_fraction=0.03)
        with open_h5(h5, 'r') as f:
            assert f.attrs['pyirena_error_fraction'] == pytest.approx(0.03)
            assert int(f.attrs['pyirena_n_errors_synthesized']) == 20
        d = readGenericNXcanSAS(str(h5.parent), h5.name)
        assert np.allclose(d['Error'], 0.03 * d['Intensity'])

    def test_changed_fraction_warns_and_keeps_cached_file(self, tmp_path, caplog):
        """A rebuild would rewrite the file and lose stored results, so the
        cached sibling is kept and the mismatch is logged instead."""
        txt = tmp_path / 'noerr.dat'
        _write_two_column(txt)
        h5 = ensure_nxcansas_sibling(txt, error_fraction=0.03)
        mtime = h5.stat().st_mtime_ns
        with caplog.at_level('WARNING', logger='pyirena.io.text_import'):
            again = ensure_nxcansas_sibling(txt, error_fraction=0.08)
        assert again == h5 and h5.stat().st_mtime_ns == mtime
        assert any('0.08' in r.getMessage() for r in caplog.records)

    def test_no_warning_when_file_had_errors(self, tmp_path, caplog):
        txt = tmp_path / 'witherr.dat'
        _write_text_file(txt)
        ensure_nxcansas_sibling(txt, error_fraction=0.03)
        with caplog.at_level('WARNING', logger='pyirena.io.text_import'):
            ensure_nxcansas_sibling(txt, error_fraction=0.08)
        assert not caplog.records


class TestTextImportSettings:

    class _FakeState:
        def __init__(self, values):
            self.values = values

        def get(self, tool, key, default=None):
            return self.values.get(key, default)

    def test_reads_both_settings(self):
        from pyirena.state.state_manager import text_import_settings
        got = text_import_settings(self._FakeState({'error_fraction': 0.02, 'q_unit': '1/nm'}))
        assert got == {'error_fraction': 0.02, 'q_unit': '1/nm', 'correlated_noise': 'ask'}

    @pytest.mark.parametrize('bad', [0, -0.1, 'x', None])
    def test_bad_fraction_falls_back_to_five_percent(self, bad):
        from pyirena.state.state_manager import text_import_settings
        assert text_import_settings(self._FakeState({'error_fraction': bad}))['error_fraction'] == 0.05


# ── Re-conversion of a file that holds stored results (issue #38) ───────────

def _add_result(h5):
    from pyirena.io.h5open import open_h5
    with open_h5(h5, 'a') as f:
        f['entry'].create_group('unified_fit_results').attrs['marker'] = 1


class TestRebuildWithStoredResults:

    def test_no_results_rebuilds_silently_without_backup(self, tmp_path):
        txt = tmp_path / 's.dat'
        _write_text_file(txt)
        ensure_nxcansas_sibling(txt, q_unit='1/A')
        asked = []
        ensure_nxcansas_sibling(txt, q_unit='1/nm', confirm_rebuild=asked.append)
        assert asked == [] and not list(tmp_path.glob('*.bak'))

    def test_headless_default_backs_up_and_recreates(self, tmp_path, caplog):
        from pyirena.io.text_import import _stored_results
        txt = tmp_path / 's.dat'
        _write_text_file(txt)
        h5 = ensure_nxcansas_sibling(txt, q_unit='1/A')
        _add_result(h5)
        with caplog.at_level('WARNING', logger='pyirena.io.text_import'):
            new = ensure_nxcansas_sibling(txt, q_unit='1/nm')
        baks = list(tmp_path.glob('*.bak'))
        assert len(baks) == 1 and '1-A_backup-' in baks[0].name
        assert _stored_results(baks[0]) == ['unified_fit_results']   # nothing lost
        assert _stored_results(new) == []
        assert any('backup' in r.getMessage() for r in caplog.records)

    def test_keep_returns_old_file_untouched(self, tmp_path):
        from pyirena.io.text_import import _stored_results
        txt = tmp_path / 's.dat'
        _write_text_file(txt)
        h5 = ensure_nxcansas_sibling(txt, q_unit='1/A')
        _add_result(h5)
        seen = []

        def keep(info):
            seen.append(info)
            return 'keep'

        again = ensure_nxcansas_sibling(txt, q_unit='1/nm', confirm_rebuild=keep)
        assert again == h5 and _stored_results(h5) == ['unified_fit_results']
        assert seen[0].reason == 'q_unit'
        assert (seen[0].old_q_unit, seen[0].new_q_unit) == ('1/A', '1/nm')
        assert '1/nm' in seen[0].describe()

    def test_cancel_raises_and_changes_nothing(self, tmp_path):
        from pyirena.io.text_import import ConversionCancelled, _stored_results
        txt = tmp_path / 's.dat'
        _write_text_file(txt)
        h5 = ensure_nxcansas_sibling(txt, q_unit='1/A')
        _add_result(h5)
        with pytest.raises(ConversionCancelled):
            ensure_nxcansas_sibling(txt, q_unit='1/nm', confirm_rebuild=lambda i: 'cancel')
        assert _stored_results(h5) == ['unified_fit_results']
        assert not list(tmp_path.glob('*.bak'))

    def test_newer_text_file_is_asked_too(self, tmp_path):
        import os
        txt = tmp_path / 's.dat'
        _write_text_file(txt)
        h5 = ensure_nxcansas_sibling(txt)
        _add_result(h5)
        later = h5.stat().st_mtime + 10
        os.utime(txt, (later, later))
        reasons = []
        ensure_nxcansas_sibling(txt, confirm_rebuild=lambda i: reasons.append(i.reason) or 'keep')
        assert reasons == ['source_newer']


# ── Source identity and foreign files (2026 year-end review #1) ─────────────

def _read_I(h5):
    from pyirena.io.hdf5 import readGenericNXcanSAS
    return readGenericNXcanSAS(str(h5.parent), h5.name)['Intensity']


def _marker(h5):
    from pyirena.io.h5open import open_h5
    with open_h5(h5, 'r') as f:
        m = f.attrs[_PROVENANCE_ATTR]
    return m.decode() if isinstance(m, bytes) else str(m)


def _write_foreign(path, sentinel):
    import h5py
    with h5py.File(path, 'w') as f:
        f.create_dataset('sentinel', data=sentinel)
    return path.read_bytes()


_ROWS_1 = [(0.01, 100.0, 5.0), (0.02, 80.0, 4.0), (0.05, 30.0, 1.5)]
_ROWS_2 = [(q, 2 * i, 2 * e) for q, i, e in _ROWS_1]


class TestSourceIdentity:

    @pytest.mark.parametrize('first', ['txt', 'dat'])
    def test_same_stem_text_files_get_separate_conversions(self, tmp_path, first):
        """x.txt and x.dat are different measurements; neither may reuse the
        other's conversion, in either order, even with equal timestamps."""
        import os
        txt, dat = tmp_path / 'x.txt', tmp_path / 'x.dat'
        _write_text_file(txt, _ROWS_1)
        _write_text_file(dat, _ROWS_2)
        os.utime(txt, (1_000_000_000, 1_000_000_000))
        os.utime(dat, (1_000_000_000, 1_000_000_000))
        order = [txt, dat] if first == 'txt' else [dat, txt]
        out = {src.suffix: ensure_nxcansas_sibling(src) for src in order}
        assert out['.txt'] != out['.dat']
        assert _marker(out['.txt']) == 'x.txt' and _marker(out['.dat']) == 'x.dat'
        np.testing.assert_allclose(sorted(_read_I(out['.txt'])), sorted(r[1] for r in _ROWS_1))
        np.testing.assert_allclose(sorted(_read_I(out['.dat'])), sorted(r[1] for r in _ROWS_2))
        # Asking again returns each one's own file, unchanged.
        for src in order:
            assert ensure_nxcansas_sibling(src) == out[src.suffix]

    def test_occupied_fallback_is_never_truncated(self, tmp_path):
        """Foreign files at x.h5 and x_NX.h5 must survive byte for byte."""
        dat = tmp_path / 'x.dat'
        _write_text_file(dat)
        b1 = _write_foreign(tmp_path / 'x.h5', 1.0)
        b2 = _write_foreign(tmp_path / 'x_NX.h5', 2.0)
        h5 = ensure_nxcansas_sibling(dat)
        assert h5.name == 'x_dat_NX.h5'
        assert (tmp_path / 'x.h5').read_bytes() == b1
        assert (tmp_path / 'x_NX.h5').read_bytes() == b2
        # A forced rebuild touches only its own file.
        ensure_nxcansas_sibling(dat, force=True)
        assert (tmp_path / 'x.h5').read_bytes() == b1
        assert (tmp_path / 'x_NX.h5').read_bytes() == b2

    def test_conversion_of_other_source_is_not_rebuilt(self, tmp_path):
        """A forced rebuild of x.dat must not touch x.txt's conversion."""
        txt, dat = tmp_path / 'x.txt', tmp_path / 'x.dat'
        _write_text_file(txt, _ROWS_1)
        _write_text_file(dat, _ROWS_2)
        h5_txt = ensure_nxcansas_sibling(txt)
        before = h5_txt.read_bytes()
        ensure_nxcansas_sibling(dat, force=True)
        ensure_nxcansas_sibling(dat, q_unit='1/nm')
        assert h5_txt.read_bytes() == before

    def test_owned_fallback_found_after_preferred_name_frees(self, tmp_path):
        """Results stored in x_NX.h5 must not be stranded when x.h5 goes away."""
        dat = tmp_path / 'x.dat'
        _write_text_file(dat)
        _write_foreign(tmp_path / 'x.h5', 1.0)
        h5 = ensure_nxcansas_sibling(dat)
        assert h5.name == 'x_NX.h5'
        (tmp_path / 'x.h5').unlink()
        assert ensure_nxcansas_sibling(dat) == h5

    def test_failed_rebuild_leaves_previous_file(self, tmp_path, monkeypatch):
        import pyirena.io.nxcansas_unified as nxu
        dat = tmp_path / 'x.dat'
        _write_text_file(dat)
        h5 = ensure_nxcansas_sibling(dat)
        before = h5.read_bytes()

        def boom(filepath, *a, **k):
            Path(filepath).write_bytes(b'half-written')   # truncates, then fails
            raise OSError("disk full")
        monkeypatch.setattr(nxu, 'create_nxcansas_file', boom)
        with pytest.raises(OSError):
            ensure_nxcansas_sibling(dat, force=True)
        assert h5.read_bytes() == before
        assert not list(tmp_path.glob('*.tmp'))

    def test_marker_and_file_name_survive_temp_write(self, tmp_path):
        from pyirena.io.h5open import open_h5
        dat = tmp_path / 'x.dat'
        _write_text_file(dat)
        h5 = ensure_nxcansas_sibling(dat)
        with open_h5(h5, 'r') as f:
            fn = f.attrs['file_name']
        assert (fn.decode() if isinstance(fn, bytes) else fn) == 'x.h5'
        assert _marker(h5) == 'x.dat'
        assert not list(tmp_path.glob('*.tmp'))
