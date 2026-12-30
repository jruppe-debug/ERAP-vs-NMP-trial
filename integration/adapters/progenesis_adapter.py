"""PXD055207: Progenesis peptide table, a 2x2 of oxygen and autophagy.

HT29 HLA-I under normoxia or hypoxia, crossed with vehicle or bafilomycin A1.
The repository's own design map records the crossing and adds the caveat that
interaction inference needs biological replication. The deposited file does
not say whether its runs are separate cultures or repeated injections, so
this adapter does not decide that from the deposit's silence. It reads the
run names instead: they are IPP_1 to IPP_10, IPP_10_2 and IPP_12, with
IPP_11 absent, so there are eleven specimens and one re-injection, not
twelve cultures and not four. The biological unit is the specimen, and
IPP_10_2 is a repeated measure of IPP_10. That reading is an inference from
the naming and is also the conservative one, because collapsing a pair costs
a unit and can never manufacture one.

Progenesis writes a zero where a peptide was not measured in a run. A zero
abundance is not a quantity, so it becomes not_detected with no abundance,
which is what the schema requires.

Normalized abundance is used; the raw and spectral-count blocks are kept in
source_row_json so the choice can be revisited.
"""

import csv
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from integration import schema  # noqa: E402

SRC = REPO / "data" / "downloads" / "PXD055207" / "HT29_Autophagy_IPP_Peptides.csv"
OUT = REPO / "data" / "processed" / "PXD055207"
ACCESSION = "PXD055207"
MEASUREMENT_TYPE = "lfq"
CELL_LINE = "HT29"

# The drug is the perturbation the binary condition tracks; oxygen is the
# other factor and is kept whole in treatment_arm, so neither is lost.
DRUG = {"VEH": "control", "BAF": "treated"}
BLOCKS = ("Normalized abundance", "Raw abundance", "Spectral counts")


def read_header(path):
    """Return (block_of_column, cell_of_column, field_names, first_data_row)."""
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle)
        block_row = next(reader)
        cell_row = next(reader)
        names = next(reader)
    blocks, cells = [], []
    block = cell = ""
    for i in range(len(names)):
        if i < len(block_row) and block_row[i].strip():
            block = block_row[i].strip()
        if i < len(cell_row) and cell_row[i].strip():
            cell = cell_row[i].strip()
        blocks.append(block)
        cells.append(cell)
    return blocks, cells, names


def quant_columns(blocks, cells, names):
    """Column index -> (cell, run) for every normalized-abundance column."""
    out = {}
    for i, block in enumerate(blocks):
        if block != "Normalized abundance":
            continue
        cell = cells[i]
        if "+" not in cell:
            raise ValueError("column " + str(i) + " has no 2x2 cell label: " + repr(cell))
        out[i] = (cell, names[i])
    if not out:
        raise ValueError("no normalized abundance columns found")
    return out


def other_block(blocks, names, want, run):
    for i, block in enumerate(blocks):
        if block == want and names[i] == run:
            return i
    return None


def gene_of(description):
    for token in description.split():
        if token.startswith("GN="):
            return token[3:]
    return ""


def specimen_of(run):
    """Sample number and re-injection index from a Progenesis run name.

    The runs are named ..._IPP_<n>, except one named ..._IPP_10_2 while
    ..._IPP_11 is absent entirely. The plain reading is that sample 11 was
    not acquired and sample 10 was injected a second time in its place. That
    is read from the naming, not from a document, so it is recorded as an
    inference; it is also the conservative reading, because collapsing the
    two costs a unit and can never manufacture one.
    """
    tail = run.rsplit("IPP_", 1)[-1]
    parts = tail.split("_")
    number = parts[0]
    reinjection = parts[1] if len(parts) > 1 else "1"
    return number, reinjection


def design_of(cell):
    oxygen, drug = cell.split("+", 1)
    if drug not in DRUG:
        raise ValueError("undefined drug arm " + repr(drug) + "; assigning it would invent a design")
    if oxygen not in ("NORM", "HYPO"):
        raise ValueError("undefined oxygen arm " + repr(oxygen))
    return oxygen, drug, DRUG[drug]


def convert(src=SRC, out_dir=OUT):
    blocks, cells, names = read_header(src)
    quant = quant_columns(blocks, cells, names)
    col = {name: i for i, name in enumerate(names) if name and blocks[i] == ""}
    raw_of = {}
    count_of = {}
    for i, (_cell, run) in quant.items():
        raw_of[i] = other_block(blocks, names, "Raw abundance", run)
        count_of[i] = other_block(blocks, names, "Spectral counts", run)

    rows = []
    with open(src, newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle)
        for _ in range(3):
            next(reader)
        for record in reader:
            if len(record) < len(names):
                continue
            sequence = record[col["Sequence"]].strip()
            if not sequence:
                continue
            gene = gene_of(record[col["Description"]])
            protein = record[col["Accession"]].strip()
            modified = record[col["Modifications"]].strip()
            anova = record[col["Anova"]].strip()
            for i, (cell, run) in quant.items():
                oxygen, drug, condition = design_of(cell)
                specimen, reinjection = specimen_of(run)
                value = record[i].strip()
                try:
                    number = float(value)
                except ValueError:
                    number = 0.0
                # Progenesis writes 0 for "not measured in this run".
                detected = number > 0.0
                extra = {
                    "peptide_identifier": record[col["Peptide identifier"]],
                    "progenesis_anova": anova,
                    "normalized_abundance": value,
                    "specimen_number": specimen,
                    "reinjection_index": reinjection,
                }
                if raw_of[i] is not None:
                    extra["raw_abundance"] = record[raw_of[i]]
                if count_of[i] is not None:
                    extra["spectral_counts"] = record[count_of[i]]
                row = {
                    "accession": ACCESSION,
                    "peptide_sequence": "".join(
                        c for c in sequence.upper() if c in schema.AMINO_ACIDS
                    ),
                    "modified_sequence": modified or sequence,
                    "source_gene": gene,
                    "source_protein": protein,
                    # The documented unit. Three runs sit inside each.
                    "biological_unit": CELL_LINE + "_" + oxygen + "_" + drug + "_s" + specimen,
                    "sample_id": run,
                    "run_id": run,
                    "condition": condition,
                    "treatment_arm": cell,
                    "measurement_type": MEASUREMENT_TYPE,
                    "detection_state": "detected_quantified" if detected else "not_detected",
                    "abundance": repr(number) if detected else "",
                    "q_value": "",
                    "hla_allele": "",
                    "isotope_channel": "",
                    "source_row_json": json.dumps(extra, sort_keys=True),
                }
                if not row["peptide_sequence"]:
                    continue
                rows.append(row)

    out_dir.mkdir(parents=True, exist_ok=True)
    target = out_dir / (ACCESSION + "_canonical.tsv")
    schema.write_table(rows, target)
    return target, rows


def main():
    if not SRC.exists():
        print("BLOCKED: " + str(SRC) + " is absent.")
        return 2
    target, rows = convert()
    units = sorted({r["biological_unit"] for r in rows})
    runs = sorted({r["run_id"] for r in rows})
    states = {}
    for r in rows:
        states[r["detection_state"]] = states.get(r["detection_state"], 0) + 1
    print(target.name + ": " + str(len(rows)) + " rows")
    print("  biological units (specimens): " + str(len(units)))
    for u in units:
        n = len({r["run_id"] for r in rows if r["biological_unit"] == u})
        print("    " + u + "  " + str(n) + " runs")
    print("  runs: " + str(len(runs)))
    print("  detection: " + str(states))
    print("  NOTE: replicate type is undocumented in the deposit. Units are")
    print("  specimens read from the run names; IPP_10_2 is a re-injection of")
    print("  IPP_10, and IPP_11 was never acquired, so HYPO+BAF holds two.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
