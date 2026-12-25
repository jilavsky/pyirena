"""Writers replace the curve the reader reads, and Q comes back in 1/Å.

2026 year-end code review, findings #2 and #3:

- #2: ``replace_nxcansas_data`` used to rewrite the *first* SASdata group it
  found under literal ``Q``/``I``/``Idev`` names, while the reader follows the
  ``@default`` chain and the ``@signal``/``@I_axes`` pointers. A scale of a
  file whose default curve was not first changed the wrong sample, and a
  renamed signal left the active curve untouched.
- #3: Q stored in ``1/nm`` was read as if it were 1/Å, and the writer then
  relabelled the unconverted numbers ``1/angstrom``.
"""
from pathlib import Path

import h5py
import numpy as np
import pytest

from pyirena.batch.manipulate import manipulate_data
from pyirena.io.hdf5 import q_unit_to_angstrom, readGenericNXcanSAS

Q = np.geomspace(0.001, 0.2, 100)
I_Z = 10 * np.exp(-(40 * Q) ** 2 / 3) + 0.1


def _add_curve(f, name, q, i, *, signal='I', q_name='Q', q_units='1/angstrom',
               dq=None, dq_units=None, dql=None, dql_units=None):
    grp = f.create_group(f'entry/{name}')
    grp.attrs['NX_class'] = 'NXsubentry'
    grp.attrs['canSAS_class'] = 'SASentry'
    grp.attrs['default'] = 'sasdata'
    sd = grp.create_group('sasdata')
    sd.attrs['NX_class'] = 'NXdata'
    sd.attrs['canSAS_class'] = 'SASdata'
    sd.attrs['signal'] = signal
    sd.attrs['I_axes'] = q_name
    ds = sd.create_dataset(signal, data=i)
    ds.attrs['units'] = '1/cm'
    ds.attrs['uncertainties'] = 'Idev'
    sd.create_dataset('Idev', data=0.05 * i).attrs['units'] = '1/cm'
    ds = sd.create_dataset(q_name, data=q)
    if q_units is not None:
        ds.attrs['units'] = q_units
    res = []
    if dq is not None:
        d = sd.create_dataset('Qdev', data=dq)
        if dq_units is not None:
            d.attrs['units'] = dq_units
        res.append('Qdev')
    if dql is not None:
        d = sd.create_dataset('dQl', data=dql)
        if dql_units is not None:
            d.attrs['units'] = dql_units
        res.append('dQl')
    if res:
        ds.attrs['resolutions'] = ','.join(res)
    return sd


def _new_file(path, default):
    f = h5py.File(path, 'w')
    f.attrs['default'] = 'entry'
    e = f.create_group('entry')
    e.attrs['NX_class'] = 'NXentry'
    e.attrs['default'] = default
    return f


def _read(path, data_path=None):
    return readGenericNXcanSAS(str(path.parent), path.name, data_path=data_path)


def _scale(path, out_dir, factor=2.0):
    res = manipulate_data(path, 'scale', {'scale_I': factor}, output_folder=out_dir,
                          verbose=False)
    assert res is not None and res.get('success', True)
    return Path(res['output_file'])


# ── #2: which curve is rewritten ─────────────────────────────────────────────

class TestReplaceWritesTheReadCurve:

    def test_non_first_default_curve(self, tmp_path):
        """Default 'z' sits after 'a' in file order. Scaling must change z and
        leave a (9×) exactly as it was."""
        src = tmp_path / 'two.h5'
        with _new_file(src, 'z') as f:
            _add_curve(f, 'a', Q, 9 * I_Z)
            _add_curve(f, 'z', Q, I_Z)
        out = _scale(src, tmp_path / 'out')
        np.testing.assert_allclose(_read(out)['Intensity'], 2 * I_Z)
        np.testing.assert_allclose(_read(out, 'entry/a/sasdata')['Intensity'], 9 * I_Z)
        np.testing.assert_allclose(_read(out, 'entry/z/sasdata')['Intensity'], 2 * I_Z)

    def test_renamed_signal(self, tmp_path):
        """A group whose signal is 'intensity' must be rewritten under that
        name, so the active curve is the scaled one."""
        src = tmp_path / 'renamed.h5'
        with _new_file(src, 'z') as f:
            _add_curve(f, 'z', Q, I_Z, signal='intensity', q_name='q')
        out = _scale(src, tmp_path / 'out')
        d = _read(out)
        np.testing.assert_allclose(d['Intensity'], 2 * I_Z)
        np.testing.assert_allclose(d['Q'], Q)
        np.testing.assert_allclose(d['Error'], 2 * 0.05 * I_Z)
        with h5py.File(out, 'r') as f:
            sd = f['entry/z/sasdata']
            assert 'I' not in sd and 'Q' not in sd   # no orphan literal names

    def test_smr_sibling_is_dropped_and_default_rewritten(self, tmp_path):
        src = tmp_path / 'usaxs.h5'
        with _new_file(src, 'z') as f:
            _add_curve(f, 'z', Q, I_Z)
            _add_curve(f, 'z_SMR', Q, 3 * I_Z, dql=0.02)
        out = _scale(src, tmp_path / 'out')
        d = _read(out)
        np.testing.assert_allclose(d['Intensity'], 2 * I_Z)
        assert d['slit_length'] == 0.0
        with h5py.File(out, 'r') as f:
            assert 'entry/z_SMR' not in f

    def test_resolution_follows_declared_name(self, tmp_path):
        from pyirena.io._nxcansas_common import replace_nxcansas_data
        src = tmp_path / 'dqw.h5'
        with _new_file(src, 'z') as f:
            sd = _add_curve(f, 'z', Q, I_Z)
            sd.create_dataset('dQw', data=0.01 * Q)
            sd['Q'].attrs['resolutions'] = 'dQw'
        written = replace_nxcansas_data(src, Q[:50], I_Z[:50], 0.05 * I_Z[:50], 0.02 * Q[:50])
        assert written == 'entry/z/sasdata'
        d = _read(src)
        np.testing.assert_allclose(d['dQ'], 0.02 * Q[:50])
        with h5py.File(src, 'r') as f:
            assert 'Qdev' not in f['entry/z/sasdata']

    def test_arbitrary_intensity_is_not_relabelled_absolute(self, tmp_path):
        from pyirena.io._nxcansas_common import replace_nxcansas_data
        src = tmp_path / 'arb.h5'
        with _new_file(src, 'z') as f:
            sd = _add_curve(f, 'z', Q, I_Z)
            sd['I'].attrs['units'] = 'arbitrary'
        replace_nxcansas_data(src, Q, 2 * I_Z, 0.1 * I_Z, None)
        with h5py.File(src, 'r') as f:
            assert f['entry/z/sasdata/I'].attrs['units'] == 'arbitrary'


# ── #3: units ────────────────────────────────────────────────────────────────

class TestQUnits:

    @pytest.mark.parametrize('units, factor', [
        (None, 1.0), ('', 1.0), ('1/angstrom', 1.0), ('1/A', 1.0), ('A^-1', 1.0),
        ('Angstrom^-1', 1.0), ('1/Å', 1.0), (b'1/angstrom', 1.0),
        ('1/nm', 0.1), ('nm^-1', 0.1), ('NM-1', 0.1), ('1/m', 1e-10),
        ('1/um', 1e-4), ('1/mm', 1e-7), ('1/pm', 100.0),
    ])
    def test_factor(self, units, factor):
        assert q_unit_to_angstrom(units) == pytest.approx(factor)

    @pytest.mark.parametrize('units', ['1/cm^2', 'degrees', 'counts', '1/furlong'])
    def test_unknown_units_rejected(self, units):
        with pytest.raises(ValueError, match='inverse length'):
            q_unit_to_angstrom(units)

    def test_nm_file_read_in_angstrom(self, tmp_path):
        src = tmp_path / 'nm.h5'
        with _new_file(src, 'z') as f:
            _add_curve(f, 'z', 10 * Q, I_Z, q_units='1/nm', dq=0.1 * Q * 10,
                       dql=0.15, dql_units='1/nm')
        d = _read(src)
        np.testing.assert_allclose(d['Q'], Q)
        np.testing.assert_allclose(d['dQ'], 0.1 * Q)          # no own units: Q's
        assert d['slit_length'] == pytest.approx(0.015)
        assert d['q_unit_original'] == '1/nm'
        assert d['Q_attributes']['units'] == '1/angstrom'

    def test_dq_and_slit_length_use_their_own_units(self, tmp_path):
        src = tmp_path / 'mixed.h5'
        with _new_file(src, 'z') as f:
            _add_curve(f, 'z', 10 * Q, I_Z, q_units='1/nm', dq=0.1 * Q,
                       dq_units='1/angstrom', dql=0.015, dql_units='1/angstrom')
        d = _read(src)
        np.testing.assert_allclose(d['dQ'], 0.1 * Q)
        assert d['slit_length'] == pytest.approx(0.015)

    def test_absent_units_stay_angstrom(self, tmp_path):
        src = tmp_path / 'none.h5'
        with _new_file(src, 'z') as f:
            _add_curve(f, 'z', Q, I_Z, q_units=None)
        d = _read(src)
        np.testing.assert_allclose(d['Q'], Q)
        assert d['q_unit_original'] is None

    def test_unknown_unit_file_refused(self, tmp_path):
        src = tmp_path / 'bad.h5'
        with _new_file(src, 'z') as f:
            _add_curve(f, 'z', Q, I_Z, q_units='degrees')
        with pytest.raises(ValueError, match='degrees'):
            _read(src)

    def test_scaling_nm_file_writes_converted_q(self, tmp_path):
        """Scaling used to leave Q = 0.001 and relabel it 1/angstrom."""
        src = tmp_path / 'nm.h5'
        with _new_file(src, 'z') as f:
            _add_curve(f, 'z', Q, I_Z, q_units='1/nm')
        out = _scale(src, tmp_path / 'out')
        with h5py.File(out, 'r') as f:
            q_ds = f['entry/z/sasdata/Q']
            assert q_ds.attrs['units'] == '1/angstrom'
            np.testing.assert_allclose(q_ds[()], 0.1 * Q)
        np.testing.assert_allclose(_read(out)['Q'], 0.1 * Q)

    def test_equivalent_curves_fit_the_same(self, tmp_path):
        """One curve stored in 1/Å and in 1/nm gives the same Guinier Rg."""
        from pyirena.core.simple_fits import SimpleFitModel
        rg_true = 40.0
        i = 10 * np.exp(-(rg_true * Q) ** 2 / 3)
        rgs = []
        for units, scale in (('1/angstrom', 1.0), ('1/nm', 10.0)):
            src = tmp_path / f'g_{units.replace("/", "")}.h5'
            with _new_file(src, 'z') as f:
                _add_curve(f, 'z', scale * Q, i, q_units=units)
            d = _read(src)
            m = SimpleFitModel()      # Guinier by default
            mask = d['Q'] < 1.0 / rg_true
            res = m.fit(d['Q'][mask], d['Intensity'][mask], d['Error'][mask])
            rgs.append(res['params']['Rg'])
        assert rgs[0] == pytest.approx(rg_true, rel=1e-3)
        assert rgs[1] == pytest.approx(rgs[0], rel=1e-6)
