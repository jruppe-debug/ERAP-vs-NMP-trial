"""Guards on the Stage 7 restoration.

Stage 7 existed only inside a recovery archive, and four committed stage
scripts read two of its tables. These tests fail if the restored files drift
from the archive they came from, if a conflict was ever resolved by
overwriting, or if the four published contrast counts change.

The contrast counts are the scientific content of the restore. They are
asserted literally against the figures in docs/HANDOFF_2026-12-29.txt so that
a later edit to the pipeline cannot quietly move them.
"""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
STAGE7 = REPO / "reports" / "stage7"
INVENTORY = REPO / "recovery" / "ARCHIVE_INVENTORY.tsv"
CONFLICTS = REPO / "recovery" / "RESTORE_CONFLICTS.tsv"
DIFFERENTIAL = STAGE7 / "ERAP1_all_accession_differential_elution.tsv"

# docs/HANDOFF_2026-12-29.txt section 3: peptides, gained, lost, retained.
PUBLISHED_CONTRASTS = {
    ("PXD054491", "WT_ERAP1i_vs_WT_DMSO"): (614, 22, 133, 417),
    ("PXD054491", "ERAP1_KO_vs_WT_DMSO"): (614, 44, 70, 480),
    ("PXD054494", "WT_ERAP1i_vs_WT_DMSO"): (441, 29, 51, 306),
    ("PXD054494", "ERAP1_KO_vs_WT_DMSO"): (441, 41, 61, 296),
}

# The two tables jobs/stage9..12 read. Their absence is what broke the chain.
REQUIRED_BY_LATER_STAGES = [
    "ERAP1_all_accession_differential_elution.tsv",
    "ERAP1_peptide_source_proteome_link.tsv",
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


@pytest.mark.parametrize("name", REQUIRED_BY_LATER_STAGES)
def test_tables_the_later_stages_read_are_present(name):
    assert (STAGE7 / name).is_file()


def test_no_restore_conflict_was_ever_recorded():
    assert CONFLICTS.is_file(), "the restore log must exist even when empty"
    assert read_tsv(CONFLICTS) == [], "a conflict means a file was not restored; resolve it by hand"


def test_restored_files_still_match_their_archive():
    rows = [
        r
        for r in read_tsv(INVENTORY)
        if r["archive"].startswith("AACR-Stage7") and r["entry"].startswith("reports/stage7/")
    ]
    assert rows, "the Stage 7 overlay is missing from the archive inventory"
    for row in rows:
        target = REPO / row["entry"]
        assert target.is_file(), f"{row['entry']} is no longer on disk"
        assert sha256_file(target) == row["entry_sha256"], f"{row['entry']} differs from the archive"


@pytest.mark.parametrize("keys,expected", sorted(PUBLISHED_CONTRASTS.items()))
def test_published_contrast_counts(keys, expected):
    accession, contrast = keys
    rows = [
        r
        for r in read_tsv(DIFFERENTIAL)
        if r["accession"] == accession and r["contrast"] == contrast
    ]
    counts = (
        len(rows),
        sum(1 for r in rows if r["status"] == "gained"),
        sum(1 for r in rows if r["status"] == "lost"),
        sum(1 for r in rows if r["status"] == "retained"),
    )
    assert counts == expected


def test_nothing_reaches_significance_after_bh():
    rows = read_tsv(DIFFERENTIAL)
    for column in ("intensity_q_bh", "detection_q_bh"):
        values = [float(r[column]) for r in rows if r[column] not in ("", "nan")]
        assert values, f"{column} is empty"
        assert min(values) >= 0.05, (
            f"{column} now has a value below 0.05; the handoff records none. "
            "This is a scientific change, not a test to relax."
        )
