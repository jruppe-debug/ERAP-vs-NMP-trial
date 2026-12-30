"""C-0 environment and input-provenance baseline.

Records the interpreter, the resolved dependency set, the git commit, and a SHA256
for every file under the data, cache and recovery trees, so that any later change
to an input is attributable. Read-only apart from its own output.

Usage:
    python runtime/record_baseline.py [--date YYYY-MM-DD]
"""

from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
from pathlib import Path
from xml.etree import ElementTree

REPO = Path(__file__).resolve().parent.parent

# Input trees whose contents must not drift unnoticed between checkpoints.
HASHED_TREES = ["data/downloads", "cache", "recovery/source_zips", "data/manifests"]


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def hash_tree(rel: str) -> dict[str, object]:
    root = REPO / rel
    if not root.is_dir():
        return {"present": False, "file_count": 0, "total_bytes": 0, "files": {}}
    files: dict[str, dict[str, object]] = {}
    total = 0
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        size = p.stat().st_size
        total += size
        files[p.relative_to(REPO).as_posix()] = {
            "bytes": size,
            "sha256": sha256_of(p),
        }
    return {
        "present": True,
        "file_count": len(files),
        "total_bytes": total,
        "files": files,
    }


def pytest_baseline() -> dict[str, object]:
    """Run the suite and record the result. Failures are data, not errors.

    Counts come from the JUnit XML rather than the terminal summary: pytest 9 does not
    emit the trailing "N passed" line when stdout is captured, so scraping it is unsafe.
    """
    with tempfile.TemporaryDirectory() as tmp:
        xml = Path(tmp) / "report.xml"
        cmd = [
            sys.executable, "-m", "pytest", "-q", "--no-header",
            f"--junitxml={xml}",
        ]
        proc = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
        suite = ElementTree.parse(xml).getroot().find("testsuite")
        if suite is None:
            raise RuntimeError(f"pytest produced no testsuite element; rc={proc.returncode}")
        counts = {
            k: int(suite.get(k, 0))
            for k in ("tests", "failures", "errors", "skipped")
        }
        failed = [
            f"{case.get('classname')}::{case.get('name')}"
            for case in suite.iter("testcase")
            if case.find("failure") is not None or case.find("error") is not None
        ]
    counts["passed"] = (
        counts["tests"] - counts["failures"] - counts["errors"] - counts["skipped"]
    )
    return {
        "command": "python -m pytest -q --no-header --junitxml=<tmp>",
        "returncode": proc.returncode,
        "counts": counts,
        "failed_tests": failed,
        "stdout_tail": proc.stdout.strip().splitlines()[-10:],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--date", default=_dt.date.today().isoformat())
    args = ap.parse_args()

    freeze = subprocess.run(
        [sys.executable, "-m", "pip", "freeze"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    ).stdout.splitlines()

    head = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True, check=True
    ).stdout.strip()

    trees = {rel: hash_tree(rel) for rel in HASHED_TREES}

    baseline = {
        "checkpoint": "C-0",
        "generated": _dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "git_head": head,
        "interpreter": {
            "version": sys.version.split()[0],
            "full_version": sys.version,
            "executable_is_venv": ".venv" in sys.executable.replace("\\", "/"),
            "implementation": platform.python_implementation(),
        },
        "platform": {
            "system": platform.system(),
            "release": platform.release(),
            "version": platform.version(),
            "machine": platform.machine(),
        },
        "pip_freeze": freeze,
        "input_trees": trees,
        # Observed by hand before C-0 installed the missing lxml dependency. Kept verbatim
        # so the one inherited failure stays attributable once the suite is green.
        "pytest_pre_change": {
            "command": "python -m pytest -q",
            "summary_line": "1 failed, 37 passed in 12.72s",
            "failed_tests": [
                "integration/tests/test_directdia_pivot_parser.py::test_detect_html_file"
            ],
            "cause": "ImportError: Missing optional dependency 'lxml'; "
            "lxml was absent from integration/requirements.txt",
            "classification": "fixed in C-0",
        },
        "pytest": pytest_baseline(),
    }

    out = REPO / "runtime" / f"BASELINE_{args.date}.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(baseline, indent=2) + "\n", encoding="utf-8")

    for rel, t in trees.items():
        state = (
            f"{t['file_count']:>6} files  {t['total_bytes']:>13,} bytes"
            if t["present"]
            else "       (tree absent)"
        )
        print(f"{state}  {rel}")
    print(f"packages: {len(freeze)}")
    print(f"pytest: {baseline['pytest']['counts']}")
    for f in baseline["pytest"]["failed_tests"]:
        print(f"  FAILED {f}")
    print(f"wrote {out.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
