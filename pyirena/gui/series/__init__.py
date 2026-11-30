"""
pyirena.gui.series — step a tool panel through a folder of data files.

The Series drawer is pyIrena's version of Irena's Scripting Tool: a pull-out
list at the left of each fitting tool. A click loads the file into the tool,
and optionally fits it and stores the result. A timed run over the selected
files keeps the tool visible, so every fit can be watched.

* :mod:`~pyirena.gui.series.controller` — :class:`SeriesWalker`, the state
  machine (no widgets);
* :mod:`~pyirena.gui.series.host` — :class:`SeriesHostMixin`, what a panel
  implements, and :func:`attach_series_drawer`;
* :mod:`~pyirena.gui.series.drawer` — :class:`SeriesDrawer`, the widget.

Design record: ``planning/series-walker/README.md``.
"""

from pyirena.gui.series.controller import ACTION_LABELS, ACTIONS, SeriesWalker
from pyirena.gui.series.host import SeriesHostMixin, attach_series_drawer

__all__ = ["ACTIONS", "ACTION_LABELS", "SeriesWalker", "SeriesHostMixin",
           "attach_series_drawer"]
