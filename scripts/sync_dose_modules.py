"""
Keep the vendored copies of pyIrena's radiation-dose modules in step.

``pyirena/core/radiation_dose.py`` (numpy only) and
``pyirena/core/radiation_dose_tables.py`` (numpy + xraydb) are the source of
truth for the radiation-dose method. Matilda carries byte-identical copies in
``matilda/dose/`` so the reduction daemon records the dose without depending
on pyIrena. The pair imports each other relatively, so both files always
travel together. This script checks or refreshes those copies.

Usage (from anywhere)::

    python scripts/sync_dose_modules.py            # report status (default)
    python scripts/sync_dose_modules.py --write    # refresh drifted copies
    python scripts/sync_dose_modules.py --write --add   # also create missing ones

``--root`` points at the folder holding the sibling repos (default: the
parent of this pyIrena checkout). Exit status is 1 when a copy has drifted
and ``--write`` was not given, so the check can run from CI or a hook.

Workflow: edit pyIrena's file, bump its ``__version__``, run pyIrena's tests
(``tests/test_radiation_dose*.py``), then ``--write`` and run the target
package's tests. Never edit a copy.
"""

from __future__ import annotations

import argparse
import re
import shutil
import sys
from pathlib import Path

PYIRENA_ROOT = Path(__file__).resolve().parents[1]
SOURCE_DIR = PYIRENA_ROOT / "pyirena" / "core"
MODULES = ("radiation_dose.py", "radiation_dose_tables.py")

#: Folder of each package's copies, relative to ``--root``.
TARGETS: dict[str, str] = {
    "Matilda": "Matilda/matilda/dose",
}

_VERSION = re.compile(r'^__version__\s*=\s*["\']([^"\']+)', re.M)


def _version(path: Path) -> str:
    m = _VERSION.search(path.read_text(encoding="utf-8"))
    return m.group(1) if m else "?"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    ap.add_argument("--root", type=Path, default=PYIRENA_ROOT.parent,
                    help="folder containing the sibling repos")
    ap.add_argument("--write", action="store_true", help="refresh drifted copies")
    ap.add_argument("--add", action="store_true",
                    help="with --write, also create copies (and their folder) where none exist")
    args = ap.parse_args(argv)

    drifted = 0
    for module in MODULES:
        source = SOURCE_DIR / module
        src_bytes = source.read_bytes()
        src_ver = _version(source)
        print(f"source  pyirena  {module}  v{src_ver}")
        for name, rel in TARGETS.items():
            repo = args.root / rel.split("/")[0]
            dst = args.root / rel / module
            if not repo.is_dir():
                print(f"skip    {name:12s} repo not found at {repo}")
                continue
            if not dst.exists():
                if args.write and args.add:
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(source, dst)
                    print(f"added   {name:12s} v{src_ver}  {dst}")
                else:
                    print(f"absent  {name:12s} (not adopted yet; --write --add to create)")
                continue
            if dst.read_bytes() == src_bytes:
                print(f"ok      {name:12s} v{src_ver}")
                continue
            old = _version(dst)
            if args.write:
                shutil.copyfile(source, dst)
                print(f"updated {name:12s} v{old} -> v{src_ver}  {dst}")
            else:
                drifted += 1
                print(f"DRIFT   {name:12s} v{old} (source v{src_ver})  {dst}")
    if drifted:
        print(f"\n{drifted} copy/copies differ from pyIrena's. Review, then run with --write.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
