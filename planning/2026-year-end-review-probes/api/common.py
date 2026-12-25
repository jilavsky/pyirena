import os, json, tempfile, logging
os.environ.setdefault("PYIRENA_STATE_DIR", "/tmp/pyirena_review/api/state")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.makedirs("/tmp/pyirena_review/api/state", exist_ok=True)
import numpy as np
from pathlib import Path
from pyirena.io.nxcansas_unified import create_nxcansas_file
W = Path("/tmp/pyirena_review/api/work"); W.mkdir(exist_ok=True)
def mk(name, q, I, e=None):
    p = W / name
    if p.exists(): p.unlink()
    create_nxcansas_file(p, q, I, e, sample_name=name)
    return p
def dump(o, n=3000):
    print(json.dumps(o, indent=1, default=str)[:n])
