"""Tests for the canonical registry.

Each test below is a way the reconciliation could quietly go wrong: by losing
an accession, by rewriting one of its two read-only inputs, or by letting a
missing file become a scientific verdict.
"""

from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "integration" / "registry" / "reconcile_registry.py"
MANIFEST = REPO / "data" / "manifests" / "accession_manifest.tsv"
STAGE6 = REPO / "reports" / "integration" / "stage6" / "stage6_accession_registry.tsv"
REGISTRY = REPO / "data" / "manifests" / "CANONICAL_REGISTRY.tsv"
AUDIT = REPO / "data" / "manifests" / "REGISTRY_AUDIT.tsv"

DISCOVERY_ONLY = {"PXD038691", "PXD056426", "PXD085470"}

EXECUTION_STATES = {
    "NOT_STARTED",
    "RUNNING",
    "COMPLETE",
    "PARTIAL",
    "BLOCKED",
    "FAILED",
    "VALIDATION_REQUIRED",
}


def rows(path: Path) -> list[dict[str, str]]:
    # utf-8-sig: the Stage 6 registry carries a byte-order mark, and reading it
    # as plain utf-8 folds the mark into its first column name.
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@pytest.fixture(scope="module")
def registry() -> list[dict[str, str]]:
    return rows(REGISTRY)


def test_manifest_is_still_thirty_four_rows():
    assert len(rows(MANIFEST)) == 34


def test_stage6_registry_is_still_thirty_seven_rows():
    assert len(rows(STAGE6)) == 37


def test_registry_is_the_union_and_nothing_more(registry):
    manifest_ids = {r["accession"] for r in rows(MANIFEST)}
    stage6_ids = {r["accession"] for r in rows(STAGE6)}
    assert {r["accession"] for r in registry} == manifest_ids | stage6_ids


def test_every_manifest_accession_survives(registry):
    manifest_ids = {r["accession"] for r in rows(MANIFEST)}
    kept = {r["accession"] for r in registry if r["in_manifest34"] == "yes"}
    assert kept == manifest_ids
    assert len(kept) == 34


def test_the_three_extra_ids_are_marked_discovery_only(registry):
    found = {r["accession"] for r in registry if r["membership"] == "discovery_only"}
    assert found == DISCOVERY_ONLY


def test_availability_and_sufficiency_are_separate_columns(registry):
    assert "data_availability" in registry[0]
    assert "evidence_sufficiency" in registry[0]


def test_sufficiency_is_not_a_function_of_availability(registry):
    """The point of separating the two fields.

    If someone later derives one from the other, every accession with the same
    availability would carry the same verdict. At least one availability value
    must therefore map to more than one verdict.
    """
    by_availability: dict[str, set[str]] = {}
    for row in registry:
        by_availability.setdefault(row["data_availability"], set()).add(
            row["evidence_sufficiency"]
        )
    assert any(len(v) > 1 for v in by_availability.values()), (
        "every availability value maps to exactly one verdict, which is what it "
        "looks like when eligibility has been derived from file presence"
    )


def test_a_fully_available_accession_can_still_be_undetermined(registry):
    row = next(r for r in registry if r["accession"] == "PXD060572")
    assert row["data_availability"] == "quant_table_local"
    assert row["evidence_sufficiency"] == "undetermined"


def test_an_accession_can_be_available_and_undetermined(registry):
    row = next(r for r in registry if r["accession"] == "PXD054097")
    assert row["data_availability"] == "quant_table_local"
    assert row["evidence_sufficiency"] == "undetermined"


def test_blocked_is_never_recorded_as_insufficient_evidence(registry):
    """A missing download is not a scientific finding."""
    for row in registry:
        if row["execution_status"] == "BLOCKED" and row["evidence_sufficiency"] == "insufficient":
            assert row["membership"] == "discovery_only", (
                f"{row['accession']}: a blocked canonical accession was scored as "
                "insufficient evidence. Unavailable is not negative."
            )


def test_every_blocked_row_names_what_unblocks_it(registry):
    for row in registry:
        if row["execution_status"] == "BLOCKED":
            assert row["blocking_reason"].strip(), f"{row['accession']} is blocked on nothing"


def test_execution_status_vocabulary_is_closed(registry):
    assert {r["execution_status"] for r in registry} <= EXECUTION_STATES


def test_blocked_and_failed_do_not_collapse(registry):
    """FAILED means it ran and did not work; nothing has failed yet."""
    assert "FAILED" not in {r["execution_status"] for r in registry}
    assert "BLOCKED" in {r["execution_status"] for r in registry}


def test_every_sufficiency_judgement_states_its_basis(registry):
    for row in registry:
        assert row["evidence_sufficiency_basis"].strip(), row["accession"]
        assert row["evidence_sufficiency_label"] == "inferred"


def test_mouse_accessions_are_identified(registry):
    """TAPBPR/TAPBPL mouse deposits are controls, never human TAPBP validation.

    The species column is what the Phase 3 rule is enforced against, so it has
    to be populated rather than blank.
    """
    species = {r["species"] for r in registry}
    assert "mouse" in species
    assert all(r["species"] for r in registry)


def test_rerunning_changes_nothing_and_writes_no_audit_rows(tmp_path):
    before = REGISTRY.read_bytes()
    audit_before = AUDIT.read_text(encoding="utf-8") if AUDIT.is_file() else ""
    proc = subprocess.run(
        [sys.executable, str(SCRIPT)], cwd=REPO, capture_output=True, text=True
    )
    assert proc.returncode == 0, proc.stderr
    assert REGISTRY.read_bytes() == before, "the registry is not deterministic"
    after = AUDIT.read_text(encoding="utf-8") if AUDIT.is_file() else ""
    assert after == audit_before, "an unchanged run appended audit rows"


def test_the_two_source_tables_are_never_rewritten():
    manifest_before = MANIFEST.read_bytes()
    stage6_before = STAGE6.read_bytes()
    subprocess.run([sys.executable, str(SCRIPT)], cwd=REPO, check=True, capture_output=True)
    assert MANIFEST.read_bytes() == manifest_before
    assert STAGE6.read_bytes() == stage6_before


def test_dry_run_writes_nothing(tmp_path):
    before = REGISTRY.read_bytes()
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--dry-run"], cwd=REPO, capture_output=True, text=True
    )
    assert proc.returncode == 0
    assert "nothing written" in proc.stdout
    assert REGISTRY.read_bytes() == before
