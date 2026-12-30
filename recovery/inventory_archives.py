"""Inventory every recovery archive before anything is extracted.

The handoff requires the inventory to exist first: once an extraction has run,
an inventory can no longer prove what the archive held before the working tree
was touched. This script therefore only reads. It never extracts.

One row per archive entry across every ZIP under recovery/source_zips/, with
the entry's uncompressed size, its stored CRC32, and the SHA256 of its content
read from inside the archive. The SHA256 is what lets a restored file be
checked later against the archive it came from, independently of the
SHA256SUMS.txt an archive may or may not carry.

Run:
    python recovery/inventory_archives.py

Writes recovery/ARCHIVE_INVENTORY.tsv. Reads the repository; writes nothing else.
"""

from __future__ import annotations

import csv
import hashlib
import sys
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
ZIP_DIR = REPO / "recovery" / "source_zips"
OUT = REPO / "recovery" / "ARCHIVE_INVENTORY.tsv"

COLUMNS = [
    "archive",
    "archive_sha256",
    "entry",
    "entry_bytes",
    "entry_crc32",
    "entry_sha256",
    "compress_type",
    "date_time",
    "is_dir",
]


def sha256_of_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_of_member(archive: zipfile.ZipFile, name: str) -> str:
    digest = hashlib.sha256()
    with archive.open(name) as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def rows_for(path: Path) -> list[dict[str, object]]:
    archive_hash = sha256_of_file(path)
    out: list[dict[str, object]] = []
    with zipfile.ZipFile(path) as archive:
        bad = archive.testzip()
        if bad is not None:
            raise RuntimeError(f"{path.name}: CRC failure in member {bad!r}")
        for info in archive.infolist():
            is_dir = info.is_dir()
            out.append(
                {
                    "archive": path.name,
                    "archive_sha256": archive_hash,
                    "entry": info.filename,
                    "entry_bytes": info.file_size,
                    "entry_crc32": format(info.CRC, "08x"),
                    "entry_sha256": "" if is_dir else sha256_of_member(archive, info.filename),
                    "compress_type": info.compress_type,
                    "date_time": "{:04d}-{:02d}-{:02d}T{:02d}:{:02d}:{:02d}".format(*info.date_time),
                    "is_dir": "yes" if is_dir else "no",
                }
            )
    return out


def main() -> int:
    archives = sorted(ZIP_DIR.glob("*.zip"))
    if not archives:
        raise RuntimeError(f"no archives under {ZIP_DIR}")

    rows: list[dict[str, object]] = []
    for path in archives:
        rows.extend(rows_for(path))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    files = sum(1 for r in rows if r["is_dir"] == "no")
    print(f"{len(archives)} archives, {len(rows)} entries ({files} files), all CRC-verified")
    print(f"wrote {OUT.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
