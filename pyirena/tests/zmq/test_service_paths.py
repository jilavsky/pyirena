"""What the ZMQ service reports is what it enforces, and it leaks no paths.

Finding 50 of the 2026 year-end review:

* ``--data-root`` was published with ``os.environ.setdefault``, so a broader
  ``PYIRENA_DATA_ROOT`` already in the environment stayed in force while the
  server reported the narrower root.
* The path-free profiles (``json_only``, ``json_images``) still returned
  ``image_path`` from image tools and ``library_path`` from the compound
  library listing, and the "no library" error named the server path.
"""
from __future__ import annotations

import json
import os

import pytest

from pyirena.zmq import protocol, server
from pyirena.zmq.options import ServerOptions


@pytest.fixture
def captured_main(monkeypatch):
    """Run ``server.main`` up to the loop; return the options it would serve."""
    seen = {}

    def fake_run(options, stop=None):
        seen["options"] = options
        seen["env_root"] = os.environ.get("PYIRENA_DATA_ROOT")
        seen["env_points"] = os.environ.get("PYIRENA_MAX_INPUT_POINTS")
        return 0

    monkeypatch.setattr(server, "run", fake_run)
    monkeypatch.setattr(server, "configure_logging", lambda options: None)
    monkeypatch.setattr(server.signal, "signal", lambda *a, **k: None)
    monkeypatch.delenv("PYIRENA_DATA_ROOT", raising=False)
    monkeypatch.delenv("PYIRENA_MAX_INPUT_POINTS", raising=False)
    monkeypatch.delenv("PYIRENA_ZMQ_CONFIG", raising=False)
    return seen


def test_data_root_flag_wins_over_a_broader_environment_root(
        captured_main, monkeypatch, tmp_path):
    broad = tmp_path
    narrow = tmp_path / "beamtime"
    narrow.mkdir()
    monkeypatch.setenv("PYIRENA_DATA_ROOT", str(broad))

    assert server.main(["--data-root", str(narrow)]) == 0
    assert captured_main["env_root"] == str(narrow)
    assert captured_main["options"].data_root == str(narrow)


def test_an_environment_root_without_the_flag_is_reported(
        captured_main, monkeypatch, tmp_path):
    monkeypatch.setenv("PYIRENA_DATA_ROOT", str(tmp_path))

    assert server.main([]) == 0
    # Still enforced (it can only narrow), and now also reported.
    assert captured_main["env_root"] == str(tmp_path)
    assert captured_main["options"].data_root == str(tmp_path)
    info = protocol._server_info_result(captured_main["options"])
    assert info["options"]["data_root"] == str(tmp_path)


def test_max_input_points_option_wins_over_the_environment(captured_main, monkeypatch):
    monkeypatch.setenv("PYIRENA_MAX_INPUT_POINTS", "999999999")

    assert server.main(["--max-input-points", "5000"]) == 0
    assert captured_main["env_points"] == "5000"


# ---------------------------------------------------------------------------
# No server paths in the path-free profiles
# ---------------------------------------------------------------------------

def _call(tool, args=None, **opts):
    raw = json.dumps({"op": "call", "tool": tool, "args": args or {}})
    return json.loads(protocol.handle_request(raw, ServerOptions(**opts)))


def test_compound_library_listing_has_no_path_in_the_default_profile():
    reply = _call("list_compound_library")
    assert reply["ok"], reply
    assert "compounds" in reply["result"]
    assert "library_path" not in reply["result"]


def test_compound_library_listing_keeps_its_path_when_files_are_allowed(tmp_path):
    reply = _call("list_compound_library", allow_files=True, data_root=str(tmp_path))
    assert reply["ok"], reply
    assert "library_path" in reply["result"]


def test_missing_library_error_names_no_path(monkeypatch):
    import pyirena.io.contrast_io as contrast_io

    def missing(name, *a, **k):
        raise FileNotFoundError("/very/secret/home/.pyirena/compounds.h5")

    monkeypatch.setattr(contrast_io, "load_compound_from_library", missing)
    reply = _call("load_compound", {"name": "water"})
    assert reply["ok"] is False
    assert reply["error"]["code"] == "NO_LIBRARY"
    text = json.dumps(reply)
    assert "library_path" not in text
    assert os.sep + ".pyirena" not in text and "compounds.h5" not in text


def test_image_replies_carry_base64_but_no_path(monkeypatch):
    from pyirena.api import control as ctrl

    def fake_image(session_id, **kwargs):
        return {"ok": True, "image_base64": "iVBORw0KGgo=",
                "image_path": "/home/operator/.cache/pyirena/fit_s1.png",
                "nested": {"output_path": "/srv/x.h5", "value": 1}}

    monkeypatch.setattr(ctrl, "get_fit_image", fake_image)
    reply = _call("get_fit_image", {"session_id": "s1"}, allow_images=True)
    assert reply["ok"], reply
    result = reply["result"]
    assert result["image_base64"] == "iVBORw0KGgo="
    assert "image_path" not in result
    assert result["nested"] == {"value": 1}


def test_strip_server_paths_leaves_other_keys_alone():
    data = {"path": "/a", "paths": ["/a", "/b"], "file_path": None,
            "rows": [{"image_path": "/x", "chi2": 1.5}], "q_min": 0.01}
    assert protocol.strip_server_paths(data) == {"rows": [{"chi2": 1.5}], "q_min": 0.01}
