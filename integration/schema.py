"""Canonical cross-platform peptide schema.

One row is one peptide measurement in one acquisition of one biological
specimen. Adapters map their own columns onto these names and hand the rows
here; nothing else in the pipeline needs to know what instrument or search
engine produced them.

Two conversions are refused rather than warned about, because both silently
manufacture evidence that was never measured:

  identification -> abundance   An identification-only row has no quantity.
                                Writing one in (a 1, a count, a score) turns
                                "this peptide was seen" into "this peptide was
                                this abundant".
  technical run -> biological   Acquisitions of one specimen are repeated
                                measures of that specimen. Counting them as n
                                inflates every downstream test.

Missing is missing. detection_state carries why a cell is empty, so a blank
abundance is never read as a zero.
"""

import json

TAB = chr(9)

REQUIRED = (
    "accession",
    "peptide_sequence",
    "sample_id",
    "biological_unit",
    "condition",
    "measurement_type",
    "detection_state",
    "source_row_json",
)

OPTIONAL = (
    "modified_sequence",
    "source_gene",
    "source_protein",
    "run_id",
    "abundance",
    "q_value",
    "hla_allele",
    "isotope_channel",
    # The deposit's own arm label. condition collapses to control/treated for
    # the test; this keeps what the study actually called the arm, so a
    # three-arm design is not silently read as two.
    "treatment_arm",
)

FIELDS = REQUIRED + OPTIONAL

# Why a cell is empty. The four states the adapter contract requires.
DETECTION_STATES = {
    "detected_quantified": "Identified and carries a quantity.",
    "detected_no_quant": "Identified, but the source reports no quantity for it.",
    "detected_below_threshold": "Identified below the documented quantification floor.",
    "not_detected": "Measured in this run and not identified.",
    "not_measured": "The sample or file does not exist for this cell.",
}

# Measurement types that cannot carry an abundance, however the source labels
# its columns. Keeping this explicit is what makes the first prohibition
# mechanical instead of a code review comment.
IDENTIFICATION_ONLY = {"identification", "dda_identification", "prm_identification"}

QUANTITATIVE = {"dia", "directdia", "psilac", "tmt", "lfq", "prm"}

MEASUREMENT_TYPES = IDENTIFICATION_ONLY | QUANTITATIVE

CONDITIONS = {"control", "treated"}

AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")


class SchemaError(ValueError):
    """A row that would misrepresent what was measured."""


def _clean_peptide(raw):
    return "".join(c for c in str(raw).upper() if c in AMINO_ACIDS)


def normalize_row(raw, mapping, accession, measurement_type, defaults=None):
    """Map one source row onto the canonical fields.

    mapping is canonical_field -> source column name. defaults fills canonical
    fields the source has no column for. The whole original row is retained in
    source_row_json so a mapping can be revisited without re-reading the
    deposit.
    """
    row = dict.fromkeys(FIELDS, "")
    row.update(defaults or {})
    for field, column in mapping.items():
        if field not in row:
            raise SchemaError("not a canonical field: {}".format(field))
        value = raw.get(column, "")
        row[field] = "" if value is None else str(value).strip()

    row["accession"] = accession
    row["measurement_type"] = measurement_type.lower()
    row["peptide_sequence"] = _clean_peptide(row["peptide_sequence"])
    row["condition"] = row["condition"].lower()
    row["source_row_json"] = json.dumps(raw, sort_keys=True, default=str)

    if not row["detection_state"]:
        if row["abundance"]:
            row["detection_state"] = "detected_quantified"
        else:
            row["detection_state"] = "detected_no_quant"
    return row


def validate_row(row, index=0):
    """Raise on anything that would misstate the measurement."""
    for field in REQUIRED:
        if not row.get(field):
            raise SchemaError("row {}: {} is required".format(index, field))

    if not row["peptide_sequence"]:
        raise SchemaError("row {}: peptide_sequence has no residues".format(index))

    if row["condition"] not in CONDITIONS:
        raise SchemaError(
            "row {}: condition is {!r}; it must be control or treated, with the "
            "original treatment label kept in its own column".format(
                index, row["condition"]
            )
        )

    if row["measurement_type"] not in MEASUREMENT_TYPES:
        raise SchemaError(
            "row {}: unknown measurement_type {!r}".format(index, row["measurement_type"])
        )

    if row["detection_state"] not in DETECTION_STATES:
        raise SchemaError(
            "row {}: unknown detection_state {!r}".format(index, row["detection_state"])
        )

    if row["measurement_type"] in IDENTIFICATION_ONLY and row["abundance"]:
        raise SchemaError(
            "row {}: measurement_type {!r} is identification-only and carries "
            "abundance {!r}. An identification is not a quantity.".format(
                index, row["measurement_type"], row["abundance"]
            )
        )

    if row["detection_state"] in ("not_detected", "not_measured") and row["abundance"]:
        raise SchemaError(
            "row {}: detection_state {!r} carries abundance {!r}. Missing is "
            "missing.".format(index, row["detection_state"], row["abundance"])
        )

    if row["abundance"]:
        try:
            value = float(row["abundance"])
        except ValueError:
            raise SchemaError(
                "row {}: abundance {!r} is not numeric".format(index, row["abundance"])
            )
        if value == 0.0:
            raise SchemaError(
                "row {}: abundance is 0. Record the reason it is empty in "
                "detection_state instead of imputing a zero.".format(index)
            )
    return row


def validate_table(rows):
    """Row checks, then the one check that only the whole table can make."""
    for i, row in enumerate(rows):
        validate_row(row, i)

    units = {r["biological_unit"] for r in rows}
    runs = {r["run_id"] for r in rows if r["run_id"]}
    if runs and units == runs:
        raise SchemaError(
            "every biological_unit equals a run_id ({} of each). Technical "
            "acquisitions are repeated measures of a specimen, not independent "
            "units of inference.".format(len(units))
        )
    return rows


def write_table(rows, path):
    """Canonical column order, atomically."""
    validate_table(rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".partial")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(TAB.join(FIELDS) + chr(10))
        for row in rows:
            fh.write(TAB.join(row.get(f, "") for f in FIELDS) + chr(10))
    tmp.replace(path)
    return path
