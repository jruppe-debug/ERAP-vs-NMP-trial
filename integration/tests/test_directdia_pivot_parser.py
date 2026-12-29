from pathlib import Path
import pandas as pd
from openpyxl import Workbook

from integration.ingest.parse_directdia_pivots import file_signature, read_tables


def test_detect_html_file(tmp_path):
    p = tmp_path / "pivot.xls"
    p.write_text("<html><body><table><tr><th>Peptide</th><th>Intensity</th></tr><tr><td>SLYNTVATL</td><td>10</td></tr></table></body></html>", encoding="utf-8")
    sig = file_signature(p)
    assert sig["signature"] == "HTML_TABLE"
    tables, parser = read_tables(p, sig["signature"])
    assert parser == "pandas_read_html"
    assert list(tables.values())[0].iloc[0, 0] == "SLYNTVATL"


def test_detect_delimited_text_with_xls_extension(tmp_path):
    p = tmp_path / "pivot.xls"
    p.write_text("Peptide\tCondition\tIntensity\nSLYNTVATL\tcontrol\t12\n", encoding="utf-8")
    sig = file_signature(p)
    assert sig["signature"] == "TEXT_DELIMITED"
    tables, _ = read_tables(p, sig["signature"])
    assert list(tables.values())[0].loc[0, "Peptide"] == "SLYNTVATL"


def test_detect_ooxml_by_signature_not_extension(tmp_path):
    p = tmp_path / "pivot.xls"
    wb = Workbook()
    ws = wb.active
    ws.title = "Pivot"
    ws.append(["Peptide", "Intensity"])
    ws.append(["SLYNTVATL", 42])
    wb.save(p)
    sig = file_signature(p)
    assert sig["signature"] == "ZIP_OOXML_OR_CONTAINER"
    tables, parser = read_tables(p, sig["signature"])
    assert parser == "pandas_excel_openpyxl_signature"
    assert tables["Pivot"].loc[0, "Peptide"] == "SLYNTVATL"


def test_unknown_binary_is_not_guessed(tmp_path):
    p = tmp_path / "pivot.xls"
    p.write_bytes(b"\x00\x01\x02\x03\x04\x05")
    sig = file_signature(p)
    assert sig["signature"] == "UNKNOWN_BINARY"
    try:
        read_tables(p, sig["signature"])
    except ValueError as exc:
        assert "refusing to guess" in str(exc)
    else:
        raise AssertionError("Unknown binary should fail safely")
