"""PXD054417: a DIA-NN precursor report, collapsed to peptides per run.

The deposit is one row per precursor per run, not a peptide-by-sample matrix,
and config/ACCESSION_DESIGN_MAP_STAGE3.md fixes two rules for it before any
code is written: keep the input levels separate, and do not read the
precursor report as if it were already a peptide matrix. Both are honoured
here. Charge states of one stripped sequence are summed within a run, which
is what DIA-NN's own MaxLFQ does one level up, and the precursor count is
kept in source_row_json so the collapse can be undone.

The design is 2 timepoints x 3 input amounts x 3 replicates, 18 runs. The
timepoint is the treatment axis: the SDRF annotates 0h as untreated and 72h
as the IFN-gamma arm. The input amount is a loading titration of the same
cell line, so it is a pairing key and never a treatment. The replicate index
carries no documented type in the SDRF -- the column holds a bare 1, 2, 3 --
so r1 to r3 are kept as technical acquisitions of one specimen. That is the
conservative reading: collapsing them can only cost units, never invent them.
Three paired units is therefore the ceiling this deposit can support, and
integration/power.py will say what that ceiling can detect.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from integration import schema

REPO = Path(__file__).resolve().parents[2]
SRC = REPO / "data" / "downloads" / "PXD054417" / "Panc1_HLAp_Small_DIA_DIANN_main_Report.tsv"
OUT = REPO / "data" / "processed" / "PXD054417"
ACCESSION = "PXD054417"
CELL_LINE = "Panc1"
MEASUREMENT_TYPE = "dia"
TAB = chr(9)

# The run name carries the design: ..._<timepoint>_<input>_<replicate>.wiff
TIMEPOINTS = {"0h": ("control", "untreated_0h"), "72h": ("treated", "IFN_gamma_72h")}
INPUTS = ("1e6", "5e6", "1e7")

# DIA-NN's own run-level filters. Anything above these is not an identification
# in this deposit's own terms, so it is not carried as one.
Q_MAX = 0.01


def design_of(run: str) -> tuple[str, str, str, str]:
    """Timepoint, input amount, replicate and condition from one run name."""
    stem = run.replace(".wiff", "")
    parts = stem.split("_")
    timepoint = next((p for p in parts if p in TIMEPOINTS), "")
    amount = next((p for p in parts if p in INPUTS), "")
    replicate = next((p for p in parts if p.startswith("r") and p[1:].isdigit()), "")
    if not timepoint or not amount or not replicate:
        raise ValueError(
            "run name does not carry the documented design: " + run
        )
    condition, arm = TIMEPOINTS[timepoint]
    return amount, replicate, condition, arm


def collapse(path: Path) -> dict:
    """Sum precursor quantities to one value per stripped sequence per run."""
    peptides: dict[tuple[str, str], dict] = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter=TAB):
            q = float(row["Q.Value"])
            if q > Q_MAX:
                continue
            run = row["Run"]
            sequence = row["Stripped.Sequence"].strip().upper()
            key = (run, sequence)
            entry = peptides.get(key)
            if entry is None:
                entry = {
                    "run": run,
                    "sequence": sequence,
                    "quantity": 0.0,
                    "q_value": q,
                    "precursors": 0,
                    "modified": set(),
                    "genes": row.get("Genes", "").strip(),
                    "proteins": row.get("Protein.Ids", "").strip(),
                }
                peptides[key] = entry
            quantity = row.get("Precursor.Normalised", "").strip()
            if quantity:
                entry["quantity"] += float(quantity)
            entry["q_value"] = min(entry["q_value"], q)
            entry["precursors"] += 1
            entry["modified"].add(row.get("Modified.Sequence", "").strip())
    return peptides


def convert(peptides: dict) -> list[dict]:
    """One canonical row per peptide per run, the collapse kept in the source."""
    mapping = {
        "peptide_sequence": "stripped_sequence",
        "modified_sequence": "modified_sequences",
        "source_gene": "genes",
        "source_protein": "protein_ids",
        "run_id": "run",
        "q_value": "q_value",
        "abundance": "precursor_normalised_sum",
        "sample_id": "sample_id",
        "biological_unit": "biological_unit",
        "condition": "condition",
        "treatment_arm": "treatment_arm",
    }
    rows = []
    for (run, sequence), entry in peptides.items():
        amount, replicate, condition, arm = design_of(run)
        quantity = entry["quantity"]
        raw = {
            "run": run,
            "stripped_sequence": sequence,
            "modified_sequences": ";".join(sorted(m for m in entry["modified"] if m)),
            "genes": entry["genes"],
            "protein_ids": entry["proteins"],
            "q_value": repr(entry["q_value"]),
            "precursor_normalised_sum": repr(quantity) if quantity > 0.0 else "",
            "sample_id": CELL_LINE + "_" + arm + "_" + amount,
            "biological_unit": CELL_LINE + "_" + amount,
            "condition": condition,
            "treatment_arm": arm,
            "input_cells": amount,
            "replicate": replicate,
            "precursors_collapsed": entry["precursors"],
            "diann_q_value_cutoff": Q_MAX,
        }
        rows.append(
            schema.normalize_row(
                raw,
                mapping,
                ACCESSION,
                MEASUREMENT_TYPE,
                defaults={
                    "detection_state": (
                        "detected_quantified" if quantity > 0.0 else "detected_no_quant"
                    )
                },
            )
        )
    return rows


def main() -> int:
    if not SRC.exists():
        print("BLOCKED: " + str(SRC) + " is not in this clone.")
        return 2
    rows = convert(collapse(SRC))
    schema.validate_table(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    target = OUT / "PXD054417_canonical.tsv"
    schema.write_table(rows, target)

    units = sorted({r["biological_unit"] for r in rows})
    arms = sorted({r["treatment_arm"] for r in rows})
    runs = len({r["run_id"] for r in rows})
    print(target.name + ": " + str(len(rows)) + " peptide-run measurements")
    print("  " + str(runs) + " acquisitions collapse to " + str(len(units))
          + " paired units: " + ", ".join(units))
    print("  arms: " + ", ".join(arms))
    print("  replicate type undocumented in the SDRF; r1-r3 kept as technical")
    return 0


if __name__ == "__main__":
    sys.exit(main())
