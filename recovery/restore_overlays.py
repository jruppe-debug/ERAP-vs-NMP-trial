"""Restore an overlay archive into the working tree without overwriting anything.

The Stage 7 code and its 21 output tables exist in exactly one place: inside
recovery/source_zips/AACR-Stage7-Integration-Overlay-2026-12-29.zip. Four
committed stage scripts read two of those tables, so the chain cannot run until
they are back on disk.

The rule this script enforces is that a restore adds files and never replaces
one. Every entry lands in one of three states:

    absent     - written
    identical  - already on disk, byte for byte; left alone
    CONFLICT   - on disk and different; NOT written, recorded for a human

A CONFLICT is not resolved here in either direction. Taking the archive's copy
would destroy a newer result; taking the disk copy would silently drop the
archive's. Both belong to someone's judgement, not to a script.

Planning is complete before any byte is written: every entry is classified and
every hash checked against the archive's own SHA256SUMS.txt first, so a bad
archive aborts with the working tree untouched rather than half-extracted.

Entries that are package documentation rather than repository content
(README, SHA256SUMS, the package manifest) would land in the repository root,
which is not where they belong. They go to recovery/overlay_docs/<archive>/
instead, so the provenance travels with the restore without littering the root.

Run:
    python recovery/restore_overlays.py --list
    python recovery/restore_overlays.py --archive <name.zip> --dry-run
    python recovery/restore_overlays.py --archive <name.zip>

Writes recovery/RESTORE_CONFLICTS.tsv and the restored files. The archive is
left in place: it is part of the provenance chain, not a temporary container.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
ZIP_DIR = REPO / "recovery" / "source_zips"
CONFLICT_LOG = REPO / "recovery" / "RESTORE_CONFLICTS.tsv"
DOC_ROOT = REPO / "recovery" / "overlay_docs"

DEFAULT_ARCHIVE = "AACR-Stage7-Integration-Overlay-2026-12-29.zip"

# Package-level files that describe the archive rather than belonging to the
# repository tree. Routed to recovery/overlay_docs/<archive>/ instead of root.
PACKAGE_DOCS = {"SHA256SUMS.txt"}
PACKAGE_DOC_SUFFIXES = ("_PACKAGE_MANIFEST.txt",)
PACKAGE_DOC_PREFIXES = ("README",)

COLUMNS = [
    "archive",
    "entry",
    "target",
    "state",
    "archive_bytes",
    "archive_sha256",
    "disk_bytes",
    "disk_sha256",
]


def is_package_doc(name: str) -> bool:
    if "/" in name:
        return False
    return (
        name in PACKAGE_DOCS
        or name.endswith(PACKAGE_DOC_SUFFIXES)
        or name.startswith(PACKAGE_DOC_PREFIXES)
    )


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def declared_hashes(archive: zipfile.ZipFile) -> dict[str, str]:
    """Parse the archive's own SHA256SUMS.txt, if it carries one."""
    if "SHA256SUMS.txt" not in archive.namelist():
        return {}
    text = archive.read("SHA256SUMS.txt").decode("utf-8")
    out: dict[str, str] = {}
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        digest, _, name = line.partition("  ")
        if digest and name:
            out[name.strip()] = digest.lower()
    return out


def target_for(archive_name: str, entry: str) -> Path:
    if is_package_doc(entry):
        return DOC_ROOT / Path(archive_name).stem / entry
    return REPO / entry


def plan(archive_path: Path) -> tuple[list[dict[str, object]], list[str]]:
    """Classify every entry and verify it against the archive's declared hashes.

    Returns the rows and the list of hash problems. Nothing is written.
    """
    rows: list[dict[str, object]] = []
    problems: list[str] = []

    with zipfile.ZipFile(archive_path) as archive:
        bad = archive.testzip()
        if bad is not None:
            problems.append(f"CRC failure in member {bad!r}")
            return rows, problems

        declared = declared_hashes(archive)

        for info in archive.infolist():
            if info.is_dir():
                continue
            data = archive.read(info.filename)
            digest = sha256_bytes(data)

            expected = declared.get(info.filename)
            if expected is not None and expected != digest:
                problems.append(
                    f"{info.filename}: content hash {digest} does not match the "
                    f"archive's own SHA256SUMS.txt entry {expected}"
                )

            target = target_for(archive_path.name, info.filename)
            if not target.exists():
                state = "absent"
                disk_bytes: object = ""
                disk_hash = ""
            else:
                disk_hash = sha256_file(target)
                disk_bytes = target.stat().st_size
                state = "identical" if disk_hash == digest else "CONFLICT"

            rows.append(
                {
                    "archive": archive_path.name,
                    "entry": info.filename,
                    "target": target.relative_to(REPO).as_posix(),
                    "state": state,
                    "archive_bytes": info.file_size,
                    "archive_sha256": digest,
                    "disk_bytes": disk_bytes,
                    "disk_sha256": disk_hash,
                }
            )

    return rows, problems


def write_restored(archive_path: Path, rows: list[dict[str, object]]) -> int:
    """Write only the entries classified `absent`, then verify each on disk."""
    written = 0
    with zipfile.ZipFile(archive_path) as archive:
        for row in rows:
            if row["state"] != "absent":
                continue
            target = REPO / str(row["target"])
            target.parent.mkdir(parents=True, exist_ok=True)
            data = archive.read(str(row["entry"]))
            # Exclusive create: if anything appeared under this path since the
            # plan was made, fail rather than overwrite it.
            with open(target, "xb") as handle:
                handle.write(data)
            after = sha256_file(target)
            if after != row["archive_sha256"]:
                raise RuntimeError(
                    f"{row['target']}: wrote {after}, expected {row['archive_sha256']}"
                )
            written += 1
    return written


def log_conflicts(rows: list[dict[str, object]]) -> None:
    conflicts = [r for r in rows if r["state"] == "CONFLICT"]
    CONFLICT_LOG.parent.mkdir(parents=True, exist_ok=True)
    with CONFLICT_LOG.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(conflicts)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", default=DEFAULT_ARCHIVE)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--list", action="store_true", help="list available archives and exit")
    args = parser.parse_args()

    if args.list:
        for path in sorted(ZIP_DIR.glob("*.zip")):
            print(f"{path.stat().st_size:>10}  {path.name}")
        return 0

    archive_path = ZIP_DIR / args.archive
    if not archive_path.is_file():
        raise RuntimeError(f"no such archive: {archive_path}")

    rows, problems = plan(archive_path)
    counts = {state: sum(1 for r in rows if r["state"] == state) for state in
              ("absent", "identical", "CONFLICT")}
    print(f"{archive_path.name}: {len(rows)} files "
          f"(absent={counts['absent']} identical={counts['identical']} "
          f"CONFLICT={counts['CONFLICT']})")

    if problems:
        print("ARCHIVE INTEGRITY FAILURE - nothing written:")
        for line in problems:
            print(f"  {line}")
        return 2

    log_conflicts(rows)
    print(f"wrote {CONFLICT_LOG.relative_to(REPO)} ({counts['CONFLICT']} rows)")

    if counts["CONFLICT"]:
        for row in rows:
            if row["state"] == "CONFLICT":
                print(f"  CONFLICT {row['target']}")
        print("Conflicting files are left as they are on disk. Resolve them by hand.")

    if args.dry_run:
        print("dry run: no files written")
        return 0

    written = write_restored(archive_path, rows)
    print(f"restored {written} files, verified by SHA256 after writing")
    return 1 if counts["CONFLICT"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
