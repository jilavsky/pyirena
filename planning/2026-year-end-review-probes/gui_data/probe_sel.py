import os, numpy as np
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='offscreen'; os.environ['PYIRENA_STATE_DIR']='/tmp/pyirena_review/gui_data/state'
from pyirena.gui._qt import QApplication, Qt
app=QApplication.instance() or QApplication([])
from pyirena.io.nxcansas_unified import create_nxcansas_file
d=Path('/tmp/pyirena_review/gui_data/ds')
q=np.geomspace(1e-3,0.2,50)
for n in ['s_25C_01.h5','s_60C_02.h5','s_60C_03.h5','s_100C_04.h5','bkg_05.h5']:
    if not (d/n).exists(): create_nxcansas_file(d/n,q,1/q,error=0.05/q,sample_name=n[:-3])
from pyirena.gui.data_selector.panel import DataSelectorPanel
p=DataSelectorPanel(); p.show()
p.current_folder=str(d); p.refresh_file_list()
fl=p.file_list
print("selection mode:",fl.selectionMode())
# case 1: filter then Ctrl+A (selectAll)
p.filter_input.setText("60C"); p.filter_files("60C")
fl.selectAll()
print("filter 60C + selectAll ->", [i.text() for i in fl.selectedItems()], " visible:", [fl.item(i).text() for i in range(fl.count()) if not fl.item(i).isHidden()])
# case 2: select all, then filter
fl.clearSelection(); p.filter_input.setText(""); p.filter_files("")
fl.selectAll(); p.filter_input.setText("60C"); p.filter_files("60C")
print("selectAll + filter 60C ->", [i.text() for i in fl.selectedItems()])
# case 3: shift-range select across hidden rows
fl.clearSelection(); p.filter_input.setText("C_0"); p.filter_files("25C|100C")
vis=[fl.item(i) for i in range(fl.count()) if not fl.item(i).isHidden()]
print("order:",[fl.item(i).text() for i in range(fl.count())])
from PySide6.QtTest import QTest
from PySide6.QtCore import QPoint
r0=fl.visualItemRect(vis[0]).center(); r1=fl.visualItemRect(vis[-1]).center()
QTest.mouseClick(fl.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, r0)
QTest.mouseClick(fl.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.ShiftModifier, r1)
print("visible:",[v.text() for v in vis]," shift-click range ->", [i.text() for i in fl.selectedItems()])
