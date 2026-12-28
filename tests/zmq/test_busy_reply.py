"""A request that arrives while abandoned work holds the worker gets BUSY.

Finding 46 of the 2026 year-end review: the service has one worker. When a
fit overran its budget the caller got TIMEOUT and the fit kept the worker;
the next request — even a ``ping`` or a close on another session — queued
behind it, was answered TIMEOUT as well, and then *ran* when the worker freed
up. A caller told that a save failed would retry and the save happened twice.
Its session was also marked stale although its request had never started.

The rule now: a TIMEOUT or BUSY reply is never followed by a state change.
These drive ``serve_one`` directly (the deadline is server logic); the
oversized-message test needs a real socket.
"""
from __future__ import annotations

import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import pytest

from pyirena.zmq import protocol, server
from pyirena.zmq.options import ServerOptions


@pytest.fixture
def pool():
    executor = ThreadPoolExecutor(max_workers=1)
    yield executor
    executor.shutdown(wait=False, cancel_futures=True)


@pytest.fixture(autouse=True)
def _clean_stale():
    protocol.reset_stale()
    yield
    protocol.reset_stale()


class _Recorder:
    """Stands in for ``protocol.handle_parsed``: the first call is slow."""

    def __init__(self, first_call_s: float) -> None:
        self.first_call_s = first_call_s
        self.ran: list[str] = []
        self.first_finished = threading.Event()
        self._lock = threading.Lock()

    def __call__(self, envelope, options=None):
        with self._lock:
            first = not self.ran
            self.ran.append(envelope.get("id"))
        if first:
            time.sleep(self.first_call_s)
            self.first_finished.set()
        return protocol.make_reply({"ran": envelope.get("id")}, envelope.get("id"))


def _serve(payload, pool, options):
    return json.loads(server.serve_one(json.dumps(payload), options, pool))


def _wait_until_free(pool, timeout=5.0):
    deadline = time.time() + timeout
    while server.worker_busy(pool) is not None:
        assert time.time() < deadline, "abandoned work never finished"
        time.sleep(0.02)


def test_a_request_behind_abandoned_work_is_answered_busy_and_never_runs(
        monkeypatch, pool):
    recorder = _Recorder(first_call_s=0.8)
    monkeypatch.setattr(protocol, "handle_parsed", recorder)
    options = ServerOptions(request_budget_s=0.2)

    first = _serve({"op": "call", "tool": "run_fit", "id": "slow",
                    "args": {"session_id": "A"}}, pool, options)
    assert first["error"]["code"] == "TIMEOUT"

    started = time.perf_counter()
    second = _serve({"op": "call", "tool": "save_unified_fit", "id": "save",
                     "args": {"session_id": "B"}}, pool, options)
    assert time.perf_counter() - started < 0.15        # answered at once
    assert second["ok"] is False
    assert second["error"]["code"] == "BUSY"
    assert second["id"] == "save"
    assert second["error"]["retry_after_s"] > 0
    assert "not run" in second["error"]["message"]

    # Let the abandoned fit finish; the refused save must still not have run.
    assert recorder.first_finished.wait(5)
    _wait_until_free(pool)
    assert recorder.ran == ["slow"]


def test_only_the_session_whose_request_started_is_marked_stale(monkeypatch, pool):
    monkeypatch.setattr(protocol, "handle_parsed", _Recorder(first_call_s=0.8))
    options = ServerOptions(request_budget_s=0.2)

    _serve({"op": "call", "tool": "run_fit", "args": {"session_id": "A"}}, pool, options)
    _serve({"op": "close_session", "args": {"session_id": "B"}}, pool, options)

    assert protocol.is_session_stale("A")
    assert not protocol.is_session_stale("B")


def test_ping_is_answered_while_busy(monkeypatch, pool):
    monkeypatch.setattr(protocol, "handle_parsed", _Recorder(first_call_s=0.8))
    options = ServerOptions(request_budget_s=0.2)

    _serve({"op": "call", "tool": "run_fit", "args": {"session_id": "A"}}, pool, options)
    started = time.perf_counter()
    pong = _serve({"op": "ping", "id": "p"}, pool, options)
    assert time.perf_counter() - started < 0.15
    assert pong["ok"] is True
    assert pong["result"]["pong"] is True
    assert pong["result"]["busy"] is True
    assert "run_fit" in pong["result"]["busy_with"]


def test_requests_run_again_once_the_worker_is_free(monkeypatch, pool):
    recorder = _Recorder(first_call_s=0.5)
    monkeypatch.setattr(protocol, "handle_parsed", recorder)
    options = ServerOptions(request_budget_s=0.2)

    _serve({"op": "call", "tool": "run_fit", "id": "slow",
            "args": {"session_id": "A"}}, pool, options)
    assert recorder.first_finished.wait(5)
    _wait_until_free(pool)

    reply = _serve({"op": "call", "tool": "get_fit_quality", "id": "next",
                    "args": {"session_id": "B"}}, pool, options)
    assert reply["ok"] is True
    assert recorder.ran == ["slow", "next"]


def test_the_socket_limit_leaves_room_for_a_protocol_refusal():
    options = ServerOptions(max_message_mb=1)
    assert server.socket_max_message_bytes(options) > options.max_message_bytes


def test_an_oversized_request_gets_a_reply_over_a_real_socket():
    zmq = pytest.importorskip("zmq")
    import socket as pysocket

    with pysocket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    options = ServerOptions(bind=f"tcp://127.0.0.1:{port}", max_message_mb=1,
                            request_budget_s=5)
    stop = server._Stopping()
    thread = threading.Thread(target=server.run, args=(options, stop), daemon=True)
    thread.start()

    ctx = zmq.Context.instance()
    sock = ctx.socket(zmq.REQ)
    sock.setsockopt(zmq.LINGER, 0)
    sock.setsockopt(zmq.RCVTIMEO, 5000)
    sock.connect(options.bind)
    try:
        big = json.dumps({"op": "open_dataset",
                          "args": {"q": [0.001] * 150_000, "intensity": [1.0] * 150_000}})
        assert len(big) > options.max_message_bytes
        sock.send_string(big)
        try:
            reply = json.loads(sock.recv_string())
        except zmq.Again:
            pytest.fail("an oversized request got no reply at all")
        assert reply["ok"] is False
        assert reply["error"]["code"] == "MESSAGE_TOO_LARGE"
    finally:
        sock.close()
        stop.requested = True
        thread.join(timeout=5)


def test_the_reference_client_raises_busy():
    pytest.importorskip("zmq")
    from pyirena.zmq.client import PyIrenaBusy, PyIrenaClient, PyIrenaError

    reply = protocol.make_error("BUSY", "worker busy", "retry", retry_after_s=2.5)
    client = PyIrenaClient.__new__(PyIrenaClient)      # no socket needed
    with pytest.raises(PyIrenaBusy) as info:
        client._result(reply)
    assert isinstance(info.value, PyIrenaError)        # old handlers still catch it
    assert info.value.code == "BUSY"
    assert info.value.retry_after_s == 2.5
