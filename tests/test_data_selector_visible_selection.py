"""Data Selector and Data Explorer act on what is visible, in display order.

Review findings 33, 35, 36: a filter used to hide files that stayed selected
(Plot, Tabulate, Report, export and batch fit then processed them); actions
disagreed on order (click order vs list order); trend plots put files with no
X value at their row number on a temperature axis; Tabulate placed Modeling
populations by position and had no columns for three population types.
"""
from __future__ import annotations

import inspect
import os

import numpy as np
import pytest

try:
    from pyirena.gui._qt import QApplication
except ImportError:                                  # pragma: no cover
    pytest.skip("Qt not available", allow_module_level=True)

NAMES = ['s_25C_01.h5', 's_60C_02.h5', 's_60C_03.h5', 's_100C_04.h5', 'bkg_05.h5']


@pytest.fixture(scope="module")
def app():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    return QApplication.instance() or QApplication([])


@pytest.fixture
def folder(tmp_path):
    from pyirena.io.nxcansas_unified import create_nxcansas_file
    q = np.geomspace(1e-3, 0.2, 30)
    for n in NAMES:
        create_nxcansas_file(tmp_path / n, q, 1 / q, error=0.05 / q, sample_name=n[:-3])
    return tmp_path


@pytest.fixture
def selector(app, folder):
    from pyirena.gui.data_selector.panel import DataSelectorPanel
    p = DataSelectorPanel()
    p.current_folder = str(folder)
    p.refresh_file_list()
    yield p
    p.close()


def _texts(items):
    return [i.text() for i in items]


# ── #33 Data Selector ───────────────────────────────────────────────────────

def test_filter_deselects_hidden_files(selector):
    fl = selector.file_list
    fl.selectAll()
    selector.filter_input.setText("60C")
    selector.filter_files("60C")
    assert sorted(_texts(fl.selectedItems())) == ['s_60C_02.h5', 's_60C_03.h5']
    assert sorted(_texts(selector.visible_selection())) == ['s_60C_02.h5', 's_60C_03.h5']


def test_visible_selection_is_in_display_order(selector):
    fl = selector.file_list
    rows = [fl.item(i) for i in range(fl.count())]
    for i in (4, 0, 2):                    # "click" order
        rows[i].setSelected(True)
    assert _texts(selector.visible_selection()) == [rows[i].text() for i in (0, 2, 4)]


def test_every_action_uses_the_visible_selection():
    from pyirena.gui.data_selector import panel
    src = inspect.getsource(panel)
    assert "self.file_list.selectedItems()" not in src


# ── #33 Data Explorer file tree ─────────────────────────────────────────────

def test_file_tree_selection_order_and_filter(app, folder):
    from pyirena.gui.hdf5viewer.file_tree import FileTreeWidget
    t = FileTreeWidget()
    t.set_folder(str(folder))
    assert t.wait_for_scan(10)        # folders are listed in the background
    root = t._tree.invisibleRootItem()
    shown = [root.child(i).text(0) for i in range(root.childCount())]
    for i in (4, 0, 2):
        root.child(i).setSelected(True)
    assert [os.path.basename(p) for p in t.get_selected_paths()] == [shown[i] for i in (0, 2, 4)]

    t._tree.clearSelection()
    t._tree.selectAll()
    t.set_filter("60C")
    assert sorted(os.path.basename(p) for p in t.get_selected_paths()) == \
        ['s_60C_02.h5', 's_60C_03.h5']
    assert len(t._tree.selectedItems()) == 2
    t.close()


# ── #35 trend X value ───────────────────────────────────────────────────────

def test_missing_x_value_is_none_not_row_number():
    from pyirena.gui.hdf5viewer.main_window import _collect_x_value
    temp = {"type": "sortkey", "sort_index": 2}
    assert _collect_x_value("s_60C_02.h5", "s_60C_02.h5", 1, temp) == pytest.approx(60.0)
    assert _collect_x_value("ref_03.h5", "ref_03.h5", 2, temp) is None
    assert _collect_x_value("ref_03.h5", "ref_03.h5", 2, {"type": "order"}) == 3.0
    assert _collect_x_value("ref_03.h5", "ref_03.h5", 2,
                            {"type": "path", "path": "/no/such/value"}) is None


def test_collect_window_skips_and_counts_rows_without_x(app):
    from pyirena.gui.hdf5viewer.collect_window import CollectWindow
    from pyirena.gui.table_utils import rows_to_csv_text
    rows = [{"file": "a", "x_value": 25.0, "y_value": 1.0, "y_error": None},
            {"file": "b", "x_value": None, "y_value": 2.0, "y_error": None}]
    w = CollectWindow(rows=rows, x_label="Temperature", y_label="Rg", title="t")
    assert "1 without an X value" in w._status.text()
    csv = rows_to_csv_text(["File", "T", "Rg"], [["b", None, 2.0]])
    assert csv.splitlines()[1] == "b,,2"
    w.close()


# ── #36 Tabulate Modeling populations ───────────────────────────────────────

def test_tabulate_places_populations_by_true_index(selector, monkeypatch):
    import pyirena.gui.data_selector.panel as panel
    import pyirena.io.nxcansas_modeling as iomod

    fake = {
        'chi_squared': 1.0, 'background': 0.0, 'q_min': 0.001, 'q_max': 0.2,
        'populations': [
            {'population_index': 1, 'enabled': True, 'pop_type': 'unified_level',
             'label': 'one', 'G': 11.0, 'Rg': 50.0, 'derived': {}},
            {'population_index': 3, 'enabled': True, 'pop_type': 'mass_fractal',
             'label': 'three', 'Phi': 0.1, 'Radius': 20.0, 'Dv': 2.3, 'derived': {}},
        ],
    }
    monkeypatch.setattr(iomod, "load_modeling_results", lambda path: fake)
    captured = {}

    class _Win:
        def set_data(self, headers, rows, default_path):
            captured["h"], captured["r"] = headers, rows

        def show(self): pass
        def raise_(self): pass
        def activateWindow(self): pass
        def isVisible(self): return True

    monkeypatch.setattr(panel, "TabulateResultsWindow", _Win)
    selector.tabulate_results_window = None
    for cb in (selector.unified_fit_result_checkbox, selector.size_dist_checkbox,
               selector.simple_fits_checkbox, selector.waxs_peakfit_checkbox,
               selector.saxs_morph_checkbox):
        cb.setChecked(False)
    selector.modeling_checkbox.setChecked(True)
    selector.file_list.item(0).setSelected(True)
    selector.tabulate_results()

    h, row = captured["h"], captured["r"][0]
    val = dict(zip(h, row))
    assert val['MOD_P1_label'] == 'one'
    assert float(val['MOD_P1_G']) == pytest.approx(11.0)
    assert not val.get('MOD_P2_label')                 # population 2 not fitted
    assert val['MOD_P3_label'] == 'three'
    assert float(val['MOD_P3_mf_Dv']) == pytest.approx(2.3)
    for t, prefix in (('guinier_porod', 'gp_'), ('surface_fractal', 'sf2_')):
        for n in iomod.POPULATION_RESULT_PARAMS[t]:
            assert f'MOD_P1_{prefix}{n}' in h


def test_writer_and_table_agree_on_population_parameters():
    """Every name the shared table lists is what the writer stores."""
    import pyirena.io.nxcansas_modeling as iomod
    src = inspect.getsource(iomod.save_modeling_results)
    for names in iomod.POPULATION_RESULT_PARAMS.values():
        for n in names:
            assert f"'{n}'" in src, n
