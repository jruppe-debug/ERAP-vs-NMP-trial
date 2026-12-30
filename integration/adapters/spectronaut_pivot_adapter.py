"""Spectronaut / DirectDIA pivot report -> canonical schema.

The deposited report is wide: one row per precursor, and one column per sample
per measurement. Each sample column header carries the design in its name,

    [4] H1048_SMG1i_CV_-50_bio4.EG.TotalQuantity (Settings)
         |     |        |     |
         |     |        |     biological replicate culture
         |     |        search-setting arm, kept separate, never pooled
         |     treatment
         cell line

so the melt reads the design off the header rather than off a sample sheet
that this deposit does not include.

CV -50 and CV -65 are two search settings over the same acquisitions, not two
experiments. They are parsed into separate outputs and never combined.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from integration import schema

REPO = Path(__file__).resolve().parents[2]
PIVOTS = REPO / "data" / "processed" / "PXD066995" / "directdia_pivots"
OUT = REPO / "data" / "processed" / "PXD066995" / "canonical"

ACCESSION = "PXD066995"
MEASUREMENT_TYPE = "directdia"
QUANTITY_SUFFIX = ".EG.TotalQuantity (Settings)"
QVALUE_SUFFIX = ".EG.Qvalue"

# Spectronaut writes any of these where it has no value.
MISSING = {"", "nan", "NaN", "NA", "None", "Filtered", "#N/A"}

TREATMENTS = {"ctrl": "control", "SMG1i": "treated"}


def parse_sample(header, suffix):
    """H1048_SMG1i_CV_-50_bio4 from a decorated column header.

    Returns None for a column that is not a sample measurement.
    """
    if not header.endswith(suffix):
        return None
    name = header[: -len(suffix)]
    if name.startswith("["):
        name = name.split("]", 1)[1].strip()
    return name


def design_of(sample):
    """Read cell line, treatment and replicate off the sample name."""
    parts = sample.split("_")
    if len(parts) < 2:
        raise schema.SchemaError("cannot read a design from sample {!r}".format(sample))
    cell_line = parts[0]
    treatment = parts[1]
    if treatment not in TREATMENTS:
        raise schema.SchemaError(
            "sample {!r} has treatment token {!r}, which is not one of {}. "
            "Guessing it would assign an arm this deposit does not state.".format(
                sample, treatment, sorted(TREATMENTS)
            )
        )
    replicate = parts[-1]
    return {
        "biological_unit": "{}_{}".format(cell_line, replicate),
        "condition": TREATMENTS[treatment],
    }


def strip_modifications(modified):
    """ELV[+16]GK -> ELVGK, without assuming a bracket style."""
    out = []
    depth = 0
    for ch in modified:
        if ch in "[(":
            depth += 1
        elif ch in "])":
            depth = max(0, depth - 1)
        elif depth == 0:
            out.append(ch)
    return "".join(out)


def convert(path):
    with open(path, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=schema.TAB)
        headers = reader.fieldnames or []
        samples = {}
        for header in headers:
            name = parse_sample(header, QUANTITY_SUFFIX)
            if name:
                samples.setdefault(name, {})["quantity"] = header
            name = parse_sample(header, QVALUE_SUFFIX)
            if name:
                samples.setdefault(name, {})["qvalue"] = header

        if not samples:
            raise schema.SchemaError("no sample quantity columns in {}".format(path.name))

        rows = []
        for raw in reader:
            modified = (raw.get("EG.IntModifiedPeptide") or "").strip("_")
            peptide = strip_modifications(modified)
            if not peptide:
                continue
            for sample, columns in sorted(samples.items()):
                quantity = (raw.get(columns.get("quantity", ""), "") or "").strip()
                qvalue = (raw.get(columns.get("qvalue", ""), "") or "").strip()
                has_quantity = quantity not in MISSING
                has_identification = qvalue not in MISSING

                if has_quantity:
                    state = "detected_quantified"
                elif has_identification:
                    state = "detected_no_quant"
                else:
                    state = "not_detected"

                row = dict.fromkeys(schema.FIELDS, "")
                row.update(design_of(sample))
                row["accession"] = ACCESSION
                row["sample_id"] = sample
                row["run_id"] = sample
                row["measurement_type"] = MEASUREMENT_TYPE
                row["detection_state"] = state
                row["peptide_sequence"] = peptide
                row["modified_sequence"] = modified
                row["source_gene"] = (raw.get("PG.Genes") or "").strip()
                row["source_protein"] = (raw.get("PG.ProteinGroups") or "").strip()
                row["abundance"] = quantity if has_quantity else ""
                row["q_value"] = qvalue if has_identification else ""
                # The precursor row, not the melted cell: one source row is one
                # precursor across all samples, and that is what to go back to.
                row["source_row_json"] = '{{"_source_file": {}, "_source_row_number": {}, "sample": {}}}'.format(
                    _json_str(raw.get("_source_file", "")),
                    _json_str(raw.get("_source_row_number", "")),
                    _json_str(sample),
                )
                rows.append(row)
    return rows, sorted(samples)


def _json_str(value):
    text = str(value).replace(chr(92), chr(92) * 2).replace('"', chr(92) + '"')
    return '"' + text + '"'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pivots", default=str(PIVOTS))
    parser.add_argument("--out", default=str(OUT))
    args = parser.parse_args()

    pivots = sorted(Path(args.pivots).glob("*_text_table.tsv"))
    if not pivots:
        print("BLOCKED: no parsed pivot tables under {}".format(args.pivots))
        print("  unblock with: python integration/ingest/parse_directdia_pivots.py")
        return 2

    out_dir = Path(args.out)
    for path in pivots:
        cv = "minus65" if "CV_-65" in path.name else "minus50"
        rows, samples = convert(path)
        target = out_dir / "PXD066995_{}_canonical.tsv".format(cv)
        schema.write_table(rows, target)
        units = sorted({r["biological_unit"] for r in rows})
        states = {}
        for row in rows:
            states[row["detection_state"]] = states.get(row["detection_state"], 0) + 1
        print("{}: {} rows, {} samples, {} biological units".format(
            target.name, len(rows), len(samples), len(units)))
        print("  samples: {}".format(", ".join(samples)))
        print("  units:   {}".format(", ".join(units)))
        print("  states:  {}".format(states))
    return 0


if __name__ == "__main__":
    sys.exit(main())
