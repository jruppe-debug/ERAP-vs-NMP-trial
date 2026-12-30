"""The schema's job is to refuse rows that misstate what was measured."""

import pytest

from integration import schema


def good_row(**overrides):
    row = dict.fromkeys(schema.FIELDS, "")
    row.update({
        "accession": "PXD054097",
        "peptide_sequence": "SLYNTVATL",
        "sample_id": "specimen_1",
        "biological_unit": "patient_1",
        "condition": "treated",
        "measurement_type": "dia",
        "detection_state": "detected_quantified",
        "abundance": "1234.5",
        "source_row_json": "{}",
    })
    row.update(overrides)
    return row


def test_identification_cannot_carry_abundance():
    row = good_row(measurement_type="identification", abundance="1")
    with pytest.raises(schema.SchemaError, match="not a quantity"):
        schema.validate_row(row)


def test_identification_without_abundance_is_fine():
    schema.validate_row(good_row(
        measurement_type="identification",
        abundance="",
        detection_state="detected_no_quant",
    ))


def test_missing_is_not_zero():
    with pytest.raises(schema.SchemaError, match="imputing a zero"):
        schema.validate_row(good_row(abundance="0"))


def test_not_detected_cannot_carry_abundance():
    row = good_row(detection_state="not_detected", abundance="50")
    with pytest.raises(schema.SchemaError, match="Missing is"):
        schema.validate_row(row)


def test_not_measured_is_distinct_from_not_detected():
    # An absent file and an absent peptide are different facts and the
    # vocabulary keeps them apart.
    assert "not_measured" in schema.DETECTION_STATES
    assert "not_detected" in schema.DETECTION_STATES
    assert schema.DETECTION_STATES["not_measured"] != schema.DETECTION_STATES["not_detected"]


def test_technical_runs_cannot_be_the_unit_of_inference():
    rows = [
        good_row(sample_id="s1", run_id="run_1", biological_unit="run_1"),
        good_row(sample_id="s2", run_id="run_2", biological_unit="run_2"),
        good_row(sample_id="s3", run_id="run_3", biological_unit="run_3"),
    ]
    with pytest.raises(schema.SchemaError, match="repeated measures"):
        schema.validate_table(rows)


def test_three_acquisitions_of_one_specimen_are_one_unit():
    rows = [
        good_row(sample_id="s1", run_id="run_{}".format(i), biological_unit="patient_1")
        for i in (1, 2, 3)
    ]
    schema.validate_table(rows)


def test_condition_vocabulary_is_closed():
    with pytest.raises(schema.SchemaError, match="control or treated"):
        schema.validate_row(good_row(condition="smg1i_10uM"))


def test_every_required_field_is_enforced():
    for field in schema.REQUIRED:
        with pytest.raises(schema.SchemaError, match=field):
            schema.validate_row(good_row(**{field: ""}))


def test_normalize_retains_the_whole_source_row():
    raw = {"Peptide": "SLYNTVATL", "Area": "900", "InstrumentNote": "keep me"}
    row = schema.normalize_row(
        raw,
        {"peptide_sequence": "Peptide", "abundance": "Area"},
        accession="PXD054097",
        measurement_type="dia",
        defaults={"sample_id": "s1", "biological_unit": "p1", "condition": "control"},
    )
    assert "InstrumentNote" in row["source_row_json"]
    assert "keep me" in row["source_row_json"]
    schema.validate_row(row)


def test_normalize_rejects_an_unknown_target_field():
    with pytest.raises(schema.SchemaError, match="not a canonical field"):
        schema.normalize_row({}, {"invented_field": "X"}, "PXD1", "dia")
