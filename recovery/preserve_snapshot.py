"""C-1 repository preservation snapshot.

Records the recoverable state of the working tree BEFORE any checkpoint writes to
it, and audits which on-disk files a recovery-archive restore would collide with.
Read-only with respect to everything except its own two outputs.

Outputs:
    recovery/PRESERVATION_SNAPSHOT_<date>.json
    recovery/OVERWRITE_AUDIT.tsv

Usage:
    python recovery/preserve_snapshot.py [--date YYYY-MM-DD]
"""

from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import platform
import subprocess
import sys
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
ZIP_DIR = REPO / "recovery" / "source_zips"

# Artifacts the handoff names as irreplaceable; absence is itself a finding.
PRESERVE_TARGETS = [
    "docs/HANDOFF_2026-12-29.txt",
    "docs/CHAT_LOG_REFERENCES.md",
    "reports/PRESPEC_TAPBP_2026-12-27.md",
    "reports/integration/STATISTICAL_PLAN.md",
    "reports/integration/EXECUTION_PLAN.md",
    "reports/integration/FULL_WORKFLOW_2027.md",
    "data/manifests/accession_manifest.tsv",
    "reports/integration/stage6/stage6_accession_registry.tsv",
    "integration/config/accession_roles.yaml",
    "config/ACCESSION_DESIGN_MAP_STAGE3.md",
    # Added after the first snapshot: the abstract and poster are the deliverable
    # the whole schedule exists to produce, and the first pass left them out.
    "reports/AACR_abstract_2027.md",
    "reports/AACR_poster_2027.pptx",
    "reports/stage8/MASTER_PROJECT_OUTLINE.md",
    "reports/stage12_presentation_checkpoint/INITIAL_RESEARCHER_SLIDE_OUTLINE.md",
]


def git(*args: str) -> str:
    out = subprocess.run(
        ["git", *args], cwd=REPO, capture_output=True, text=True, check=True
    )
    return out.stdout.rstrip("\n")


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def tracked_inventory() -> list[dict[str, object]]:
    rows = []
    for rel in git("ls-files").splitlines():
        if not rel:
            continue
        p = REPO / rel
        if not p.is_file():
            rows.append({"path": rel, "present": False, "bytes": None, "sha256": None})
            continue
        rows.append(
            {
                "path": rel,
                "present": True,
                "bytes": p.stat().st_size,
                "sha256": sha256_of(p),
            }
        )
    return rows


def porcelain_inventory() -> dict[str, list[str]]:
    """Untracked and ignored entries, as git reports them (directories stay collapsed)."""
    untracked, ignored = [], []
    raw = git("status", "--porcelain=v1", "--ignored=matching", "--untracked-files=normal")
    for line in raw.splitlines():
        if not line:
            continue
        code, _, rest = line.partition(" ")
        entry = rest.strip().strip('"')
        if code == "??":
            untracked.append(entry)
        elif code == "!!":
            ignored.append(entry)
    return {"untracked": sorted(untracked), "ignored": sorted(ignored)}


def archive_inventory() -> list[dict[str, object]]:
    if not ZIP_DIR.is_dir():
        return []
    rows = []
    for zp in sorted(ZIP_DIR.glob("*.zip")):
        try:
            with zipfile.ZipFile(zp) as zf:
                entries = len(zf.infolist())
                bad = zf.testzip()
        except zipfile.BadZipFile as exc:
            rows.append(
                {
                    "archive": zp.name,
                    "bytes": zp.stat().st_size,
                    "sha256": sha256_of(zp),
                    "entries": None,
                    "readable": False,
                    "first_bad_entry": None,
                    "error": f"BadZipFile: {exc}",
                }
            )
            continue
        rows.append(
            {
                "archive": zp.name,
                "bytes": zp.stat().st_size,
                "sha256": sha256_of(zp),
                "entries": entries,
                "readable": True,
                "first_bad_entry": bad,
                "error": None,
            }
        )
    return rows


RUNTIME_CACHE_PREFIXES = (".pytest_cache/", "__pycache__/", ".ruff_cache/", ".mypy_cache/")


def path_class_of(entry: str) -> str:
    normalized = entry.replace("\\", "/")
    if any(part + "/" in "/" + normalized for part in (p.rstrip("/") for p in RUNTIME_CACHE_PREFIXES)):
        return "runtime_cache"
    return "repository_content"


def overwrite_audit() -> list[dict[str, object]]:
    """For every archive entry, report whether a restore would land on an existing file.

    Classification:
        absent    - nothing on disk at that path; restore is a pure addition
        identical - on-disk bytes already equal the archive entry
        CONFLICT  - a different file is already there; restore must refuse it

    Each row also carries path_class. A test runner's own cache differs from
    the archived copy after any test run, and burying a conflict over a
    scientific table among those is how a real one gets missed.
    """
    rows = []
    if not ZIP_DIR.is_dir():
        return rows
    for zp in sorted(ZIP_DIR.glob("*.zip")):
        try:
            zf = zipfile.ZipFile(zp)
        except zipfile.BadZipFile:
            continue
        with zf:
            for info in zf.infolist():
                if info.is_dir():
                    continue
                target = REPO / info.filename
                if not target.exists():
                    status, disk_sha = "absent", ""
                else:
                    disk_sha = sha256_of(target)
                    zip_sha = hashlib.sha256(zf.read(info)).hexdigest()
                    status = "identical" if disk_sha == zip_sha else "CONFLICT"
                rows.append(
                    {
                        "archive": zp.name,
                        "entry": info.filename,
                        "entry_bytes": info.file_size,
                        "entry_crc32": format(info.CRC, "08x"),
                        "path_class": path_class_of(info.filename),
                        "disk_status": status,
                        "disk_bytes": target.stat().st_size if target.exists() else "",
                        "disk_sha256": disk_sha,
                    }
                )
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--date", default=_dt.date.today().isoformat())
    args = ap.parse_args()

    status_porcelain = git("status", "--porcelain=v1")
    tracked = tracked_inventory()
    archives = archive_inventory()
    audit = overwrite_audit()

    preserved = {}
    for rel in PRESERVE_TARGETS:
        p = REPO / rel
        preserved[rel] = (
            {"present": True, "bytes": p.stat().st_size, "sha256": sha256_of(p)}
            if p.is_file()
            else {"present": False, "bytes": None, "sha256": None}
        )

    snapshot = {
        "checkpoint": "C-1",
        "generated": _dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "git": {
            "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
            "head": git("rev-parse", "HEAD"),
            "head_subject": git("log", "-1", "--pretty=%s"),
            "remotes": git("remote", "-v").splitlines(),
            "main_head": git("rev-parse", "main"),
            "working_tree_clean": status_porcelain == "",
            "dirty_entries": status_porcelain.splitlines(),
        },
        "platform": {
            "python": sys.version.split()[0],
            "implementation": platform.python_implementation(),
            "system": platform.system(),
            "release": platform.release(),
            "machine": platform.machine(),
        },
        "tracked_files": {"count": len(tracked), "files": tracked},
        "working_tree": porcelain_inventory(),
        "recovery_archives": archives,
        "preserve_targets": preserved,
        "overwrite_audit": {
            "entries_examined": len(audit),
            "absent": sum(1 for r in audit if r["disk_status"] == "absent"),
            "identical": sum(1 for r in audit if r["disk_status"] == "identical"),
            "conflict": sum(1 for r in audit if r["disk_status"] == "CONFLICT"),
            "conflict_repository_content": sum(
                1
                for r in audit
                if r["disk_status"] == "CONFLICT" and r["path_class"] == "repository_content"
            ),
            "conflict_runtime_cache": sum(
                1
                for r in audit
                if r["disk_status"] == "CONFLICT" and r["path_class"] == "runtime_cache"
            ),
            "detail_file": "recovery/OVERWRITE_AUDIT.tsv",
        },
    }

    out_json = REPO / "recovery" / f"PRESERVATION_SNAPSHOT_{args.date}.json"
    out_json.write_text(json.dumps(snapshot, indent=2) + "\n", encoding="utf-8")

    cols = [
        "archive",
        "entry",
        "entry_bytes",
        "entry_crc32",
        "disk_status",
        "disk_bytes",
        "disk_sha256",
    ]
    out_tsv = REPO / "recovery" / "OVERWRITE_AUDIT.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in audit:
            fh.write("\t".join(str(row[c]) for c in cols) + "\n")

    missing = [k for k, v in preserved.items() if not v["present"]]
    print(f"branch={snapshot['git']['branch']} head={snapshot['git']['head'][:8]}")
    print(f"working_tree_clean={snapshot['git']['working_tree_clean']}")
    print(f"tracked={len(tracked)} archives={len(archives)}")
    print(
        "audit: {entries_examined} entries / absent={absent} identical={identical} "
        "CONFLICT={conflict} (repository_content={conflict_repository_content} "
        "runtime_cache={conflict_runtime_cache})".format(**snapshot["overwrite_audit"])
    )
    if missing:
        print("preserve targets MISSING: " + ", ".join(missing))
    print(f"wrote {out_json.relative_to(REPO)}")
    print(f"wrote {out_tsv.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
