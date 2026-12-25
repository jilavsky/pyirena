import os
os.environ['QT_QPA_PLATFORM']='offscreen'; os.environ['PYIRENA_STATE_DIR']='/tmp/pyirena_review/gui_data/state'
from pyirena.gui._qt import QApplication, Qt
app=QApplication.instance() or QApplication([])
from pyirena.gui.hdf5viewer.file_tree import FileTreeWidget
import inspect
t=FileTreeWidget(); t.show(); t.set_folder('/tmp/pyirena_review/gui_data/ds')
tr=t._tree; root=tr.invisibleRootItem()
names=[root.child(i).text(0) for i in range(root.childCount())]; print("display order:",names)
# ctrl-click style: select last, then first, then middle
for i in (4,0,2): root.child(i).setSelected(True)
print("selected paths order:",[os.path.basename(p) for p in t.get_selected_paths()])
tr.clearSelection(); tr.selectAll(); t.set_filter("60C")
print("after selectAll + filter 60C:",[os.path.basename(p) for p in t.get_selected_paths()])
from pyirena.gui.hdf5viewer.main_window import _collect_x_value
from pyirena.gui.hdf5viewer import pyirena_readers as R
for i,n in enumerate(['s_25C_01.h5','s_60C_02.h5','ref_03.h5','s_100C_04.h5']):
    print(n, "x(Temperature)=", _collect_x_value(n, n, i, {"type":"sortkey","sort_index":2}))
