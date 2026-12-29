import json
import pandas as pd
from pathlib import Path
from integration.ingest.build_adapter_blueprint import choose, parse_columns
from integration.ingest.normalize_table import clean_seq


def test_alias_exact_match():
    col, status = choose(["Stripped.Sequence", "Precursor.Quantity"], ["stripped.sequence", "sequence"])
    assert col == "Stripped.Sequence" and status == "EXACT_ALIAS"


def test_ambiguous_not_guessed():
    col, status = choose(["Gene", "Gene Names"], ["gene", "gene.names"])
    assert status == "EXACT_ALIAS" and col == "Gene"


def test_sequence_validation_does_not_strip_modifications():
    seq, valid = clean_seq("slYNTVATL")
    assert seq == "SLYNTVATL" and valid
    seq2, valid2 = clean_seq("PEP[Oxidation]TIDE")
    assert not valid2 and "[" in seq2


def test_columns_parser():
    assert parse_columns("[Sheet1] A;B;C") == ["A", "B", "C"]


def test_normalizer_requires_explicit_peptide_mapping():
    from integration.ingest.normalize_table import CANONICAL
    assert "biological_unit" in CANONICAL
    assert "source_row_json" in CANONICAL
    assert "isotope_channel" in CANONICAL


def test_normalizer_preserves_rows_and_explicit_design(tmp_path, monkeypatch):
    import sys
    from integration.ingest import normalize_table
    source = tmp_path / "tiny.tsv"
    pd.DataFrame({
        "Stripped.Sequence": ["SIINFEKL", "PEPTIDE"],
        "Run": ["run_A", "run_B"],
        "Precursor.Quantity": [100.0, 50.0],
        "Q.Value": [0.001, 0.02],
    }).to_csv(source, sep="\t", index=False)
    mapping = tmp_path / "mapping.json"
    mapping.write_text(json.dumps({
        "peptide_sequence": "Stripped.Sequence",
        "run_id": "Run",
        "abundance": "Precursor.Quantity",
        "q_value": "Q.Value"
    }), encoding="utf-8")
    out = tmp_path / "observations.tsv"
    monkeypatch.setattr(sys, "argv", ["normalize_table", "--input", str(source), "--accession", "TEST",
        "--mapping", str(mapping), "--out", str(out), "--delimiter", "\\t"])
    normalize_table.main()
    result = pd.read_csv(out, sep="\t")
    assert len(result) == 2
    assert result.peptide_sequence.tolist() == ["SIINFEKL", "PEPTIDE"]
    assert result.run_id.tolist() == ["run_A", "run_B"]
    assert result.sequence_valid.tolist() == [True, True]
    assert "source_row_json" in result.columns
