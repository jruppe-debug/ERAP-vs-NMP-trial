"""PXD060572: DIA-NN matrices + KEY_30431.xlsx -> sample map and protein table.

KEY_30431.xlsx resolves what the handoff left open. It maps the twelve raw
file numbers in the DIA-NN column headers to twelve biological samples in
three arms of four:

    15476-15479  WT_1..WT_4            vehicle
    15480-15483  Compound_1..4         ERAP1 inhibitor
    15484-15487  ERAP1_KO_1..4         knockout

Each biological sample was acquired three times (15476_1, _2, _3). The twelve
samples are the unit of inference; the thirty-six acquisitions are not.

This deposit is a tryptic whole-proteome DIA experiment, so its rows are
source-protein evidence and not pMHC observations. HLA ligands are largely
non-tryptic and so are mostly absent from a table like this one. The protein
output therefore goes to its own file rather than into the peptide schema,
where it would sit beside ligand rows and invite a comparison the chemistry
does not support.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from integration import schema

REPO = Path(__file__).resolve().parents[2]
DOWNLOADS = REPO / "data" / "downloads" / "PXD060572"
KEY = DOWNLOADS / "KEY_30431.xlsx"
PG_MATRIX = DOWNLOADS / "Stratikos_30431_181224_report.pg_matrix.tsv"
OUT = REPO / "data" / "processed" / "PXD060572"

ACCESSION = "PXD060572"

# Arm -> the binary the test needs, keeping the arm itself alongside.
ARMS = {
    "WT": ("control", "vehicle"),
    "Compound": ("treated", "ERAP1_inhibitor"),
    "ERAP1_KO": ("treated", "ERAP1_knockout"),
}

SAMPLE_FIELDS = (
    "raw_file_number",
    "biological_sample",
    "treatment_arm",
    "condition",
    "n_technical_acquisitions",
    "technical_runs",
)


def read_key(path):
    """Raw file number -> biological sample, from the deposited key."""
    import openpyxl

    workbook = openpyxl.load_workbook(path, data_only=True)
    sheet = workbook.worksheets[0]
    mapping = {}
    for number, sample in sheet.iter_rows(min_row=2, max_col=2, values_only=True):
        if number is None or sample is None:
            continue
        mapping[str(number).strip()] = str(sample).strip()
    if not mapping:
        raise schema.SchemaError("{} resolved no samples".format(path.name))
    return mapping


def arm_of(sample):
    """WT_3 -> WT. The arm is everything before the trailing index."""
    stem = sample.rsplit("_", 1)[0]
    if stem not in ARMS:
        raise schema.SchemaError(
            "biological sample {!r} has arm {!r}, which the key does not "
            "define. Assigning it would invent a design.".format(sample, stem)
        )
    return stem


def matrix_runs(path):
    """Column header -> raw file number, for the acquisition columns."""
    with open(path, encoding="utf-8", newline="") as fh:
        headers = next(csv.reader(fh, delimiter=schema.TAB))
    runs = {}
    for header in headers:
        name = header.replace(chr(92), "/").rsplit("/", 1)[-1]
        if not name.lower().endswith(".raw"):
            continue
        number = name[:-4].split("_")[0]
        runs[header] = (number, name[:-4])
    return runs


def build_sample_map(key, runs):
    by_number = {}
    for _, (number, run) in sorted(runs.items()):
        by_number.setdefault(number, []).append(run)

    unresolved = sorted(set(by_number) - set(key))
    if unresolved:
        raise schema.SchemaError(
            "the matrix carries raw file numbers {} that KEY_30431.xlsx does "
            "not resolve".format(unresolved)
        )

    rows = []
    for number in sorted(by_number):
        sample = key[number]
        arm = arm_of(sample)
        condition, label = ARMS[arm]
        rows.append({
            "raw_file_number": number,
            "biological_sample": sample,
            "treatment_arm": label,
            "condition": condition,
            "n_technical_acquisitions": len(by_number[number]),
            "technical_runs": ";".join(sorted(by_number[number])),
        })
    return rows


def protein_long(path, runs, key):
    """Melt the protein-group matrix to one row per protein per acquisition."""
    rows = []
    with open(path, encoding="utf-8", newline="") as fh:
        for raw in csv.DictReader(fh, delimiter=schema.TAB):
            group = (raw.get("Protein.Group") or "").strip()
            gene = (raw.get("Genes") or "").strip()
            for header, (number, run) in sorted(runs.items()):
                value = (raw.get(header) or "").strip()
                if not value or value.lower() in ("nan", "na"):
                    continue
                sample = key[number]
                arm = arm_of(sample)
                condition, label = ARMS[arm]
                rows.append({
                    "accession": ACCESSION,
                    "protein_group": group,
                    "source_gene": gene,
                    "biological_sample": sample,
                    "technical_run": run,
                    "treatment_arm": label,
                    "condition": condition,
                    "abundance": value,
                })
    return rows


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
    parser.add_argument("--key", default=str(KEY))
    parser.add_argument("--matrix", default=str(PG_MATRIX))
    parser.add_argument("--out", default=str(OUT))
    args = parser.parse_args()

    key_path, matrix_path = Path(args.key), Path(args.matrix)
    for path in (key_path, matrix_path):
        if not path.exists():
            print("BLOCKED: {} is not present".format(path))
            print("  unblock by downloading it from PRIDE into data/downloads/PXD060572/")
            return 2

    key = read_key(key_path)
    runs = matrix_runs(matrix_path)
    samples = build_sample_map(key, runs)
    out_dir = Path(args.out)

    sample_map = write(samples, out_dir / "PXD060572_sample_map.tsv", SAMPLE_FIELDS)
    print("{}: {} biological samples, {} acquisitions".format(
        sample_map.name, len(samples), len(runs)))
    arms = {}
    for row in samples:
        arms[row["treatment_arm"]] = arms.get(row["treatment_arm"], 0) + 1
    print("  arms: {}".format(arms))
    print("  status: sample_condition_mapping RESOLVED by KEY_30431.xlsx")

    proteins = protein_long(matrix_path, runs, key)
    protein_path = write(
        proteins,
        out_dir / "PXD060572_protein_group_long.tsv",
        ("accession", "protein_group", "source_gene", "biological_sample",
         "technical_run", "treatment_arm", "condition", "abundance"),
    )
    print("{}: {} protein-group measurements".format(protein_path.name, len(proteins)))
    print("  evidence type: source-protein, tryptic whole proteome.")
    print("  NOT pMHC observations; no sample-level ligand adjustment is claimed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
