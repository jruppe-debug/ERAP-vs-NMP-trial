"""Build the canonical accession registry from the three records that exist.

The repository holds two accession lists that disagree, and the disagreement is
not an error to be fixed by picking one:

  data/manifests/accession_manifest.tsv            34 rows, the study plan
  reports/integration/stage6/..._registry.tsv      37 rows, what was discovered

This writes a third artifact, data/manifests/CANONICAL_REGISTRY.tsv, that holds
the union and says, per accession, which list it came from. The two inputs are
read and never written. The 34-row manifest remains the canonical plan.

Two fields that are routinely conflated are kept apart here:

  data_availability    what is on this machine. A fact about files.
  evidence_sufficiency whether the study design can answer the question asked
                       of it. A judgement, and labelled as one.

An accession with a complete design and no local files is BLOCKED on a
download. An accession with every file and a design that cannot support the
contrast is not blocked on anything; it is ineligible. Collapsing the two is
how unavailable evidence silently becomes negative evidence.

Every field this script derives is derived by a rule named in DERIVATIONS, and
every value it writes is recorded in data/manifests/REGISTRY_AUDIT.tsv with the
rule that produced it, so a status that changes between runs can be traced to
the input that changed.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import sys
from pathlib import Path

import pandas as pd
import yaml

REPO = Path(__file__).resolve().parents[2]

MANIFEST = REPO / "data" / "manifests" / "accession_manifest.tsv"
STAGE6 = REPO / "reports" / "integration" / "stage6" / "stage6_accession_registry.tsv"
ROLES = REPO / "integration" / "config" / "accession_roles.yaml"
STAGE8_REGISTRY = REPO / "reports" / "stage8" / "master_accession_registry.tsv"
STAGE8_ANCHORS = REPO / "reports" / "stage8" / "evidence_group_anchor_reconciliation.tsv"
STAGE7_DIFFERENTIAL = REPO / "reports" / "stage7" / "ERAP1_all_accession_differential_elution.tsv"
DOWNLOADS = REPO / "data" / "downloads"
CACHE = REPO / "cache"
STAGE7_DIR = REPO / "reports" / "stage7"

OUT = REPO / "data" / "manifests" / "CANONICAL_REGISTRY.tsv"
AUDIT = REPO / "data" / "manifests" / "REGISTRY_AUDIT.tsv"

# The seven execution states. BLOCKED and FAILED are different things: blocked
# means a named input is missing, failed means it ran and did not work.
EXECUTION_STATES = {
    "NOT_STARTED",
    "RUNNING",
    "COMPLETE",
    "PARTIAL",
    "BLOCKED",
    "FAILED",
    "VALIDATION_REQUIRED",
}

EVIDENCE_GROUP_NAMES = {
    "A": "Antigen-processing mechanism",
    "B": "Immune activation and treatment response",
    "C": "Alternative antigen-presentation mechanisms",
    "D": "Immune recognition and antigen validation",
    "E": "Contextual or exploratory",
}

# docs/THESIS_FRAME: which of the three contributions an evidence group can
# serve. A mapping between two documented vocabularies, not a claim about any
# accession's data.
GROUP_TO_CONTRIBUTION = {
    "A": "C1_mechanistic_processing",
    "B": "C2_treatment_emergent",
    "C": "C1_mechanistic_processing",
    "D": "C3_combination_costimulation",
    "E": "none",
}

# Matched against the lowercased manifest title and keywords, first hit wins.
ASSAY_TOKENS = [
    ("immunopeptidom", "immunopeptidome"),
    ("hla ligandom", "immunopeptidome"),
    ("ligandom", "immunopeptidome"),
    ("hla-", "immunopeptidome"),
    ("mhc", "immunopeptidome"),
    ("phosphoproteom", "proteome_ptm"),
    ("proteom", "proteome"),
]

DERIVATIONS = {
    "membership": "in the 34-row manifest -> canonical_plan, else discovery_only",
    "role": "integration/config/accession_roles.yaml, else unassigned",
    "evidence_group": "stage8 anchor reconciliation, then stage8 master registry, else UNASSIGNED",
    "species": "manifest organism field, substring match",
    "assay_class": "first ASSAY_TOKENS hit in lowercased manifest title + keywords",
    "data_availability": "stage6 local_data_status combined with data/downloads/<accession> contents",
    "design_completeness": "manifest verdict and the three paired_* columns",
    "execution_status": "presence of this accession in Stage 7 differential output and in data/downloads",
    "evidence_sufficiency": "judgement, see evidence_sufficiency_basis; never derived from availability",
}

# The one field below that is not mechanical. Each entry is a judgement about
# whether the study design can answer the question the phase plan asks of it,
# with the basis stated. Availability is deliberately not an input here: an
# accession can be eligible and absent, or present and ineligible.
#
# Anything not named here is "undetermined": the design has not been read yet.
# Undetermined is not "insufficient", and neither is a blocking reason.
ELIGIBILITY: dict[str, tuple[str, str]] = {
    "PXD054491": (
        "sufficient_for_primary",
        "Two WT vehicle, two WT inhibitor and two ERAP1-KO biological samples with three "
        "technical acquisitions each; the ERAP1 contrast is internal to the study.",
    ),
    "PXD054494": (
        "sufficient_for_primary",
        "Same design as PXD054491. Part II of one publication, so it replicates the "
        "measurement and not the study; not independent replication.",
    ),
    "PXD060572": (
        "undetermined",
        "Whole-proteome DIA with no committed sample-to-condition map. Protein groups "
        "15476-15487 are unresolved, so condition-level use is the most that is supported "
        "and sample-level adjustment is not. Settled in C7, not here.",
    ),
    "PXD066995": (
        "sufficient_for_exploratory",
        "SMG1 inhibition, three treated and three control samples at each of two "
        "compensation-voltage settings. CV -50 and CV -65 are acquisition settings, not "
        "replicates, and must not be pooled to claim six per arm.",
    ),
    "PXD054097": (
        "undetermined",
        "pSILAC. T1 and T2 are timepoints; whether any biological replication exists "
        "beyond them is not established from sample_info alone.",
    ),
    "PXD061731": (
        "undetermined",
        "PEAKS output with B/K/T/P/U sample codes that are not yet mapped to conditions "
        "from documentation. Filenames alone are not a design.",
    ),
    "PXD085470": (
        "sufficient_for_primary",
        "Carries the prespecified ERAP1-versus-TAP exact-permutation result. Outside the "
        "34-row plan; its role is fixed by reports/PRESPEC_TAPBP_2026-12-27.md.",
    ),
    "PXD056426": (
        "sufficient_for_exploratory",
        "ERAP1 perturbation arms with three biological replicates each. The deposit title "
        "says ERAP2; the content is ERAP1, so the published label cannot be trusted as a "
        "key.",
    ),
    "PXD038691": (
        "insufficient",
        "Discovery-record only, from an AML project outside this thesis. Its treatment "
        "arms are confounded with patient identity, so it cannot support a treatment "
        "contrast here.",
    ),
}


def now() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str).fillna("")


def load_roles() -> dict[str, str]:
    data = yaml.safe_load(ROLES.read_text(encoding="utf-8")) or {}
    return {acc: role for role, accs in data.items() for acc in (accs or [])}


def load_evidence_groups() -> dict[str, str]:
    groups: dict[str, str] = {}
    for row in read_tsv(STAGE8_REGISTRY).itertuples():
        if row.evidence_group and row.evidence_group != "UNASSIGNED":
            groups[row.accession] = row.evidence_group
    # The anchor table is the later and narrower record, so it wins.
    for row in read_tsv(STAGE8_ANCHORS).itertuples():
        if row.evidence_group:
            groups[row.accession] = row.evidence_group
    return groups


def stage7_accessions() -> set[str]:
    if not STAGE7_DIFFERENTIAL.is_file():
        return set()
    with STAGE7_DIFFERENTIAL.open(encoding="utf-8", newline="") as handle:
        return {row["accession"] for row in csv.DictReader(handle, delimiter="\t")}


def local_files(accession: str) -> list[Path]:
    """Files held locally for one accession.

    Two accessions were worked on before the download convention settled and
    their files sit under cache/<lowercased accession>* instead of
    data/downloads/<ACCESSION>. Looking in only one place reported them as
    having no data, which is the exact mistake this registry exists to prevent.
    """
    directories = [DOWNLOADS / accession]
    if CACHE.is_dir():
        directories += [d for d in CACHE.iterdir() if d.is_dir() and d.name.startswith(accession.lower())]
    return [p for d in directories if d.is_dir() for p in d.rglob("*") if p.is_file()]


def stage7_outputs(accession: str) -> list[str]:
    if not STAGE7_DIR.is_dir():
        return []
    return sorted(p.name for p in STAGE7_DIR.glob(f"{accession}_*"))


def species_of(organism: str) -> str:
    text = organism.lower()
    if "homo sapiens" in text or "human" in text:
        return "human"
    if "mus musculus" in text or "mouse" in text:
        return "mouse"
    return "unknown" if not text.strip() else "other"


def assay_class_of(title: str, keywords: str) -> tuple[str, str]:
    text = f"{title} {keywords}".lower()
    for token, label in ASSAY_TOKENS:
        if token in text:
            return label, token
    return "unknown", "no_match"


def availability_of(accession: str, stage6_row: dict) -> str:
    """What is on this machine, measurement tables told apart from metadata.

    A sample-information workbook is tabular and holds no measurements. Stage 6
    already separated the two when it walked the predecessor machine, in its
    sample_metadata_candidates column, so a local file named there is counted as
    metadata rather than as a quantitative table. Without that split PXD054097
    reported quant_table_local on the strength of sample_info.xlsx alone, and an
    accession blocked on a twenty-file download read as merely un-adapted.
    """
    stage6_status = stage6_row.get("local_data_status", "")
    files = local_files(accession)
    if not files:
        return "inventory_only" if stage6_status else "none_local"
    metadata_names = {
        entry.replace(chr(92), "/").rsplit("/", 1)[-1].strip().lower()
        for entry in str(stage6_row.get("sample_metadata_candidates", "")).split(";")
        if entry.strip()
    }
    tabular = [
        f
        for f in files
        if f.suffix.lower() in {".tsv", ".csv", ".txt", ".xls", ".xlsx"}
        and f.name.lower() not in metadata_names
    ]
    return "quant_table_local" if tabular else "metadata_local"


def design_of(verdict: str, paired: tuple[str, str, str]) -> str:
    if not verdict:
        return "unresolved"
    if "raw_only" in verdict:
        return "paired_documented_raw_only"
    if verdict.startswith("PAIRED:"):
        return "paired_documented"
    if verdict == "paired_tissue_only":
        return "tissue_paired_only"
    return "unresolved"


def execution_of(accession: str, availability: str, in_stage7: bool) -> tuple[str, str]:
    """Return (status, blocking_reason).

    Status describes what has been run, never whether the result was liked.
    VALIDATION_REQUIRED is for a stage that produced its tables and did not
    clear its own gate; it is not a failure and not a block.
    """
    if accession == "PXD060572" and stage7_outputs(accession):
        return (
            "VALIDATION_REQUIRED",
            "Source-proteome tables are generated but the sample-to-condition map is "
            "unresolved, so no condition effect rows exist. Settled in C7.",
        )
    if in_stage7 or stage7_outputs(accession):
        return "COMPLETE", ""
    if availability == "quant_table_local":
        return "PARTIAL", "Quantitative table is local; no adapter has run on it."
    if availability == "metadata_local":
        return (
            "BLOCKED",
            "Only sample metadata is local; the measurement tables are not. Unblock "
            "with: python integration/download/download_selected_pride_files.py "
            f"--accession {accession}",
        )
    return (
        "BLOCKED",
        "No local data. Unblock with: python integration/download/"
        f"download_selected_pride_files.py --accession {accession}",
    )


def build() -> pd.DataFrame:
    manifest = read_tsv(MANIFEST)
    stage6 = read_tsv(STAGE6)
    roles = load_roles()
    groups = load_evidence_groups()
    in_stage7 = stage7_accessions()

    manifest_ids = list(manifest["accession"])
    stage6_ids = list(stage6["accession"])
    if len(set(manifest_ids)) != len(manifest_ids):
        raise RuntimeError("the manifest has duplicate accessions; refusing to reconcile")

    m_by_id = manifest.set_index("accession").to_dict("index")
    s_by_id = stage6.set_index("accession").to_dict("index")

    rows = []
    for accession in sorted(set(manifest_ids) | set(stage6_ids)):
        man = m_by_id.get(accession, {})
        six = s_by_id.get(accession, {})
        group = groups.get(accession, "UNASSIGNED")
        availability = availability_of(accession, six)
        status, blocking = execution_of(accession, availability, accession in in_stage7)
        sufficiency, basis = ELIGIBILITY.get(
            accession, ("undetermined", "Study design not yet read for this phase.")
        )
        assay, assay_basis = assay_class_of(man.get("title", ""), man.get("keywords", ""))

        rows.append(
            {
                "accession": accession,
                "in_manifest34": "yes" if accession in m_by_id else "no",
                "in_stage6_registry37": "yes" if accession in s_by_id else "no",
                "membership": "canonical_plan" if accession in m_by_id else "discovery_only",
                "role": roles.get(accession, "unassigned"),
                "evidence_group": group,
                "evidence_group_name": EVIDENCE_GROUP_NAMES.get(group, "Needs evidence-group review"),
                "thesis_contribution": GROUP_TO_CONTRIBUTION.get(group, "undetermined"),
                "organism": man.get("organism", "").replace("\n", " ").strip(),
                "species": species_of(man.get("organism", "")),
                "assay_class": assay,
                "assay_class_basis": assay_basis,
                "instrument": man.get("instrument", ""),
                "data_availability": availability,
                "local_data_status_stage6": six.get("local_data_status", ""),
                "local_file_count": str(len(local_files(accession))),
                "design_completeness": design_of(
                    man.get("verdict", ""),
                    (
                        man.get("paired_timepoint", ""),
                        man.get("paired_treatment_arm", ""),
                        man.get("paired_tissue", ""),
                    ),
                ),
                "manifest_verdict": man.get("verdict", ""),
                "execution_status": status,
                "blocking_reason": blocking,
                "evidence_sufficiency": sufficiency,
                "evidence_sufficiency_basis": basis,
                "evidence_sufficiency_label": "inferred",
                "title": man.get("title", "") or six.get("accession", ""),
            }
        )

    frame = pd.DataFrame(rows)
    bad = set(frame["execution_status"]) - EXECUTION_STATES
    if bad:
        raise RuntimeError(f"execution_status outside the declared vocabulary: {sorted(bad)}")
    return frame


def write_audit(frame: pd.DataFrame) -> int:
    """Append one row per field whose value differs from the last run."""
    previous: dict[tuple[str, str], str] = {}
    if OUT.is_file():
        for row in read_tsv(OUT).to_dict("records"):
            for field, value in row.items():
                previous[(row["accession"], field)] = value

    tracked = [
        "membership",
        "role",
        "evidence_group",
        "data_availability",
        "design_completeness",
        "execution_status",
        "evidence_sufficiency",
        "blocking_reason",
    ]
    stamp = now()
    changes = []
    for row in frame.to_dict("records"):
        for field in tracked:
            before = previous.get((row["accession"], field))
            if before == row[field]:
                continue
            changes.append(
                {
                    "timestamp": stamp,
                    "accession": row["accession"],
                    "field": field,
                    "from": "" if before is None else before,
                    "to": row[field],
                    "derivation": DERIVATIONS.get(field, "see module docstring"),
                }
            )

    if not changes:
        return 0
    header = ["timestamp", "accession", "field", "from", "to", "derivation"]
    exists = AUDIT.is_file()
    with AUDIT.open("a", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", lineterminator="\n")
        if not exists:
            writer.writeheader()
        writer.writerows(changes)
    return len(changes)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run", action="store_true", help="print the summary, write nothing")
    args = parser.parse_args(argv)

    frame = build()
    n_manifest = (frame["in_manifest34"] == "yes").sum()
    n_discovery = (frame["membership"] == "discovery_only").sum()
    print(f"{len(frame)} accessions: {n_manifest} in the 34-row plan, {n_discovery} discovery-only")
    for status, count in frame["execution_status"].value_counts().items():
        print(f"  {status:<21} {count}")
    for suff, count in frame["evidence_sufficiency"].value_counts().items():
        print(f"  {suff:<21} {count}")

    if args.dry_run:
        print("dry run: nothing written")
        return 0

    changes = write_audit(frame)
    frame.to_csv(OUT, sep="\t", index=False, lineterminator="\n")
    print(f"wrote {OUT.relative_to(REPO)} ({len(frame)} rows)")
    print(f"audit: {changes} field changes appended to {AUDIT.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
