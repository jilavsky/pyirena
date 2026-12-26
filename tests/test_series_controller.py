"""SeriesWalker — the Series drawer's state machine, driven against a fake panel.

The walker's risk is orchestration, not maths: steps in the wrong order, a
result paired with the wrong file, a hang waiting for a fit that never
started, a run that does not stop. These tests pin those down with a fake
host whose load / fit / store succeed, fail, return early or raise.
Design: ``planning/series-walker/README.md``.
"""

from __future__ import annotations

import time

import pytest


def _require_qt() -> None:
    try:
        import pyirena.gui._qt  # noqa: F401
    except ImportError:
        pytest.skip("Qt (PySide6/PyQt6) not available", allow_module_level=True)


_require_qt()

from pyirena.gui._qt import QApplication, QTimer  # noqa: E402
from pyirena.gui.series.controller import SeriesWalker  # noqa: E402

_APP = None


@pytest.fixture(scope="module")
def qapp():
    global _APP
    _APP = QApplication.instance() or QApplication([])
    yield _APP


class FakeHost:
    """Records every call; a fit "runs" for *fit_ticks* busy polls.

    ``fail_load`` / ``fail_fit`` / ``fail_store`` / ``early_fit`` /
    ``raise_fit`` are sets of file names that misbehave in that way.
    """

    def __init__(self, fit_ticks=2, **bad):
        self.calls = []
        self.fit_ticks = fit_ticks
        self._ticks = 0
        self.result = None
        self.loaded = None
        self.bad = {k: set(v) for k, v in bad.items()}

    def _is(self, kind):
        return self.loaded in self.bad.get(kind, ())

    def series_restore(self, state):
        self.calls.append(("restore", state["tag"]))

    def series_load(self, path):
        name = path.rsplit("/", 1)[-1]
        self.calls.append(("load", name))
        if name in self.bad.get("fail_load", ()):
            return False
        self.loaded = name
        self.result = None          # panels clear the result on new data
        return True

    def series_fit_start(self):
        self.calls.append(("fit", self.loaded))
        token = self.result
        if self._is("raise_fit"):
            raise RuntimeError("boom")
        if self._is("early_fit"):
            return token            # returned before starting a job
        self._ticks = self.fit_ticks
        return token

    def series_fit_busy(self):
        if self._ticks > 0:
            self._ticks -= 1
            if self._ticks == 0 and not self._is("fail_fit"):
                self.result = {"file": self.loaded, "reduced_chi2": 1.0}
            return True
        return False

    def series_fit_outcome(self, token):
        if self.result is None or self.result is token:
            return False, f"fit of {self.loaded} failed"
        return True, f"ok {self.result['file']}"

    def series_store(self):
        self.calls.append(("store", self.loaded))
        if self._is("fail_store"):
            return False, "disk full"
        # The result being stored must belong to the file just loaded.
        assert self.result["file"] == self.loaded
        return True, ""


def _run(walker, paths, timeout=10.0, **kw):
    finished = []
    events = []
    walker.run_finished.connect(lambda *a: finished.append(a))
    walker.file_finished.connect(lambda p, ok, m: events.append((p.rsplit("/", 1)[-1], ok, m)))
    assert walker.run(paths, **kw)
    deadline = time.monotonic() + timeout
    while not finished:
        QApplication.processEvents()
        time.sleep(0.002)
        assert time.monotonic() < deadline, "walker did not finish"
    return finished[0], events


def _paths(*names):
    return [f"/data/{n}" for n in names]


def test_fit_store_runs_each_step_in_order(qapp):
    host = FakeHost()
    w = SeriesWalker(host, poll_ms=1)
    (n_ok, n_failed, stopped), events = _run(w, _paths("a", "b", "c"), action="fit_store")
    assert (n_ok, n_failed, stopped) == (3, 0, False)
    assert host.calls == [("load", "a"), ("fit", "a"), ("store", "a"),
                          ("load", "b"), ("fit", "b"), ("store", "b"),
                          ("load", "c"), ("fit", "c"), ("store", "c")]
    assert [e[:2] for e in events] == [("a", True), ("b", True), ("c", True)]
    assert events[0][2] == "ok a"
    assert not w.busy


def test_load_only_and_fit_only(qapp):
    host = FakeHost()
    _run(SeriesWalker(host, poll_ms=1), _paths("a", "b"), action="load")
    assert host.calls == [("load", "a"), ("load", "b")]

    host = FakeHost()
    _run(SeriesWalker(host, poll_ms=1), _paths("a"), action="fit")
    assert host.calls == [("load", "a"), ("fit", "a")]


def test_failure_pauses_the_run_by_default(qapp):
    host = FakeHost(fail_fit={"b"})
    (n_ok, n_failed, stopped), events = _run(
        SeriesWalker(host, poll_ms=1), _paths("a", "b", "c"), action="fit_store")
    assert (n_ok, n_failed, stopped) == (1, 1, True)
    assert ("load", "c") not in host.calls
    assert ("store", "b") not in host.calls       # never store a failed fit
    assert events[1] == ("b", False, "fit of b failed")


def test_continue_on_failure_goes_on(qapp):
    host = FakeHost(fail_load={"a"}, fail_fit={"b"}, fail_store={"c"})
    (n_ok, n_failed, stopped), events = _run(
        SeriesWalker(host, poll_ms=1), _paths("a", "b", "c", "d"),
        action="fit_store", continue_on_failure=True)
    assert (n_ok, n_failed, stopped) == (1, 3, False)
    assert [e[:2] for e in events] == [("a", False), ("b", False), ("c", False), ("d", True)]
    assert events[2][2] == "disk full"


def test_a_fit_that_never_starts_does_not_hang(qapp):
    host = FakeHost(early_fit={"a"}, raise_fit={"b"})
    (n_ok, n_failed, _), events = _run(
        SeriesWalker(host, poll_ms=1), _paths("a", "b", "c"),
        action="fit", continue_on_failure=True)
    assert (n_ok, n_failed) == (1, 2)
    assert events[0][:2] == ("a", False)
    assert events[1][:2] == ("b", False) and "boom" in events[1][2]


def test_stale_result_is_not_success(qapp):
    """A result object left over from before the fit is not this fit's result."""
    host = FakeHost(early_fit={"a"})
    orig_load = host.series_load

    def load_keeping_result(path):
        keep = host.result
        ok = orig_load(path)
        host.result = keep or {"file": "previous", "reduced_chi2": 9.0}
        return ok

    host.series_load = load_keeping_result
    (n_ok, n_failed, _), _ = _run(SeriesWalker(host, poll_ms=1), _paths("a"), action="fit")
    assert (n_ok, n_failed) == (0, 1)


def test_starting_setup_is_restored_before_every_load(qapp):
    host = FakeHost()
    _run(SeriesWalker(host, poll_ms=1), _paths("a", "b"), action="fit",
         reset_state={"tag": "S"})
    assert host.calls == [("restore", "S"), ("load", "a"), ("fit", "a"),
                          ("restore", "S"), ("load", "b"), ("fit", "b")]


def test_stop_during_the_delay_ends_at_once(qapp):
    host = FakeHost()
    w = SeriesWalker(host, poll_ms=1)
    w.file_finished.connect(lambda *a: QTimer.singleShot(10, w.stop))
    start = time.monotonic()
    (n_ok, _, stopped), _ = _run(w, _paths("a", "b", "c"), action="load", delay_s=30)
    assert time.monotonic() - start < 5
    assert n_ok == 1 and stopped
    assert host.calls == [("load", "a")]


def test_stop_during_a_fit_finishes_that_file_first(qapp):
    host = FakeHost(fit_ticks=20)
    w = SeriesWalker(host, poll_ms=1)
    w.file_started.connect(lambda p: QTimer.singleShot(0, w.stop))
    (n_ok, _, stopped), _ = _run(w, _paths("a", "b"), action="fit_store")
    assert host.calls == [("load", "a"), ("fit", "a"), ("store", "a")]
    assert n_ok == 1 and stopped


def test_second_run_refused_while_busy(qapp):
    host = FakeHost(fit_ticks=50)
    w = SeriesWalker(host, poll_ms=1)
    assert w.run(_paths("a"), action="fit")
    assert not w.run(_paths("b"), action="fit")
    while w.busy:
        QApplication.processEvents()
    assert not w.run([], action="fit")


def test_unknown_action_rejected(qapp):
    with pytest.raises(ValueError):
        SeriesWalker(FakeHost()).run(_paths("a"), action="fit_and_pray")


def test_abort_ends_a_run_whose_fit_never_reports(qapp):
    """Window closed mid-fit: the panel drops the fit's callbacks, so the walker
    must not keep polling a fit that will never be seen to finish."""
    host = FakeHost(fit_ticks=10**9)
    w = SeriesWalker(host, poll_ms=1)
    finished = []
    w.run_finished.connect(lambda *a: finished.append(a))
    assert w.run(_paths("a", "b"), action="fit")
    for _ in range(20):
        QApplication.processEvents()
    w.abort()
    assert not w.busy
    assert finished == [(0, 0, True)]
    for _ in range(20):
        QApplication.processEvents()
    assert ("load", "b") not in host.calls
