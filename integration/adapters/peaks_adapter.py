"""PXD061731: PEAKS PSM export + the submission form -> canonical rows.

The deposited code is not readable from the filename alone, so the design is
decoded from MS_sample_submission_form_v1.xlsx, which spells each code out:

    BPU-I   -> BT245parental-Untreated-Fraction I
    D13KT-II-> SU_DIPG13-K27MKO-IFN-Fraction II

giving two cell lines, two genotypes, two treatments and three fractions.

Fractions are offline separations of one preparation. They are technical, and
counting them as replicates would turn one culture into three. After the
fractions collapse, each cell line x genotype x treatment cell holds exactly
one biological unit, so this accession cannot carry a paired biological test
on its own. The adapter says so rather than producing a table that looks
testable.

Two rows of the submission form contradict themselves: BKT-III and D13KT-III
carry treated codes and untreated full names. Neither reading is privileged,
so both rows are written to a conflicts table and excluded from the canonical
output instead of being resolved by guess.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from integration import schema

REPO = Path(__file__).resolve().parents[2]
PEAKS = REPO / "cache" / "pxd061731_peaks"
FORM = REPO / "data" / "downloads" / "PXD061731" / "MS_sample_submission_form_v1.xlsx"
OUT = REPO / "data" / "processed" / "PXD061731"

ACCESSION = "PXD061731"
MEASUREMENT_TYPE = "lfq"

TREATMENT_TOKENS = {"U": ("control", "untreated"), "T": ("treated", "IFN_gamma")}


def read_form(path):
    """Code -> decoded design, with self-contradicting rows set aside."""
    import openpyxl

    workbook = openpyxl.load_workbook(path, data_only=True)
    sheet = workbook["Sample submission"]
    decoded, conflicts = {}, []
    for row in sheet.iter_rows(min_row=6, values_only=True):
        code = row[1]
        full = row[2]
        if not code or not full:
            continue
        code, full = str(code).strip(), str(full).strip()
        if "-" not in code:
            continue
        stem, fraction = code.rsplit("-", 1)
        token = stem[-1]
        if token not in TREATMENT_TOKENS:
            continue
        condition, arm = TREATMENT_TOKENS[token]
        # The full name is the check on the code, not decoration.
        name_says_untreated = "untreated" in full.lower()
        if (condition == "treated") == name_says_untreated:
            conflicts.append({
                "code": code,
                "full_name": full,
                "code_says": condition,
                "full_name_says": "control" if name_says_untreated else "treated",
                "action": "excluded; the deposit does not settle which is right",
            })
            continue
        genotype = "K27M_KO" if stem[-2] == "K" else "parental"
        cell_line = "SU_DIPG13" if stem.startswith("D13") else "BT245"
        decoded[code] = {
            "biological_unit": "{}_{}_{}".format(cell_line, genotype, arm),
            "sample_id": "{}_{}_{}".format(cell_line, genotype, arm),
            "run_id": code,
            "condition": condition,
            "treatment_arm": arm,
        }
    if not decoded:
        raise schema.SchemaError("{} decoded no samples".format(path.name))
    return decoded, conflicts


def source_code(source_file, decoded):
    """Find which decoded code a PEAKS source filename belongs to."""
    # The form writes BPU-I; the instrument wrote BPU_I.raw. Compare on a
    # single separator rather than treating that as two different samples.
    stem = source_file.replace(chr(92), "/").rsplit("/", 1)[-1]
    flat = stem.replace("-", "_").upper()
    best = None
    for code in decoded:
        token = "_" + code.replace("-", "_").upper()
        if token in flat and (best is None or len(code) > len(best)):
            best = code
    return best


def convert(psms, decoded):
    rows, unmapped = [], {}
    with open(psms, encoding="utf-8", newline="") as fh:
        for raw in csv.DictReader(fh):
            peptide = (raw.get("Peptide") or "").strip()
            if not peptide:
                continue
            code = source_code(raw.get("Source File", ""), decoded)
            if code is None:
                key = (raw.get("Source File") or "").strip()
                unmapped[key] = unmapped.get(key, 0) + 1
                continue
            area = (raw.get("Area") or "").strip()
            quantified = bool(area) and area not in ("0", "0.0", "nan", "NaN")

            row = dict.fromkeys(schema.FIELDS, "")
            row.update(decoded[code])
            row["accession"] = ACCESSION
            row["measurement_type"] = MEASUREMENT_TYPE
            row["modified_sequence"] = peptide
            row["peptide_sequence"] = "".join(
                c for c in peptide.upper() if c in schema.AMINO_ACIDS
            )
            row["source_protein"] = (raw.get("Accession") or "").strip()
            row["abundance"] = area if quantified else ""
            # PEAKS -10lgP is a score, not an error rate; it is kept as given
            # and not converted into a q-value.
            row["detection_state"] = (
                "detected_quantified" if quantified else "detected_no_quant"
            )
            row["source_row_json"] = '{{"Source File": "{}", "Scan": "{}", "-10LgP": "{}"}}'.format(
                (raw.get("Source File") or "").replace('"', "'"),
                (raw.get("Scan") or "").replace('"', "'"),
                (raw.get("-10LgP") or "").replace('"', "'"),
            )
            if row["peptide_sequence"]:
                rows.append(row)
    return rows, unmapped


def write(rows, path, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".partial")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(schema.TAB.join(fields) + chr(10))
        for row in rows:
            fh.write(schema.TAB.join(str(row.get(f, "")) for f in fields) + chr(10))
    tmp.replace(path)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--psms", default=str(PEAKS / "db.psms.csv"))
    parser.add_argument("--form", default=str(FORM))
    parser.add_argument("--out", default=str(OUT))
    args = parser.parse_args()

    psms, form = Path(args.psms), Path(args.form)
    for path in (psms, form):
        if not path.exists():
            print("BLOCKED: {} is not present".format(path))
            return 2

    decoded, conflicts = read_form(form)
    rows, unmapped = convert(psms, decoded)
    out_dir = Path(args.out)

    target = schema.write_table(rows, out_dir / "PXD061731_canonical.tsv")
    units = sorted({r["biological_unit"] for r in rows})
    runs = sorted({r["run_id"] for r in rows})
    print("{}: {} PSM rows".format(target.name, len(rows)))
    print("  {} technical fractions collapse to {} biological units".format(
        len(runs), len(units)))

    cells = {}
    for row in rows:
        cells[row["biological_unit"]] = cells.get(row["biological_unit"], 0) + 1
    print("  units: {}".format(", ".join(units)))

    if conflicts:
        path = write(conflicts, out_dir / "PXD061731_label_conflicts.tsv",
                     ("code", "full_name", "code_says", "full_name_says", "action"))
        print("  CONFLICT: {} codes contradict their own full names -> {}".format(
            len(conflicts), path.name))
        for row in conflicts:
            print("    {} is {!r}".format(row["code"], row["full_name"]))

    if unmapped:
        print("  {} source files matched no decoded code ({} PSMs)".format(
            len(unmapped), sum(unmapped.values())))

    print("  GATE: every biological unit holds n=1. A paired biological test")
    print("  is not available from this accession alone; its arms are")
    print("  descriptive until a second independent culture exists.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
