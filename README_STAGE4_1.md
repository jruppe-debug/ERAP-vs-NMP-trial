# AACR Stage 4.1 — PXD066995 DirectDIA Pivot Parser

This patch addresses the two Stage 3 profile errors for the files ending in
`_Pivot.xls`. The error came from pandas being unable to infer an engine from
the extension/content combination. This parser inspects the file signature and
uses an explicit reader instead of assuming that `.xls` necessarily means a
BIFF workbook.

## Install

Extract this ZIP into the existing repository root, merging the `integration/`
folder. Keep the original downloaded files unchanged.

## Run

```powershell
python -m pytest -q integration\tests
python integration\ingest\parse_directdia_pivots.py
```

Default input:

`data/downloads/PXD066995/`

The parser discovers files containing `Pivot` and ending `.xls`/`.xlsx`.

To specify the two expected files explicitly:

```powershell
python integration\ingest\parse_directdia_pivots.py --files `
  H1048_SMG1i_directDIA_CV_-50_no-rep3_Report_immunopeptidomics_v2_Pivot.xls `
  H1048_SMG1i_directDIA_CV_-65_no-rep3_Report_immunopeptidomics_v2_Pivot.xls
```

## Format handling

- OLE2/BIFF `.xls`: `pandas` with explicit `engine="xlrd"`.
- ZIP/OOXML workbook bytes (even if the extension is `.xls`): explicit `openpyxl`.
- HTML tables saved with `.xls`: `pandas.read_html`.
- Excel 2003 SpreadsheetML XML: standard-library XML reader.
- Tab/comma/semicolon/pipe text saved with `.xls`: delimiter detection.
- Unknown binary formats: fail visibly; do not guess.

## Outputs

- One TSV and Parquet file per sheet/table under `data/processed/PXD066995/directdia_pivots/`.
- Audit report at `reports/integration/PXD066995_pivot_parse_audit.tsv`.
- Source file SHA-256, detected signature, selected parser, sheet name, row and column counts, original column names and output paths are recorded.
- Output tables include `_source_accession`, `_source_file`, `_source_sheet`, and `_source_row_number` provenance columns.

This is a file-format parser only. It does not assign biological replicates, map samples to conditions, filter peptides, infer HLA alleles, merge CV -50 and CV -65, or perform differential statistics. Keep those two CV configurations separate and join them to `file_sample_matching.csv` / condition metadata in the next step.

## If it still fails

Send the generated audit row for each file. In particular, the `signature`, `first_16_bytes_hex`, `head_preview`, and error fields will tell us whether the files are BIFF, OOXML, HTML, SpreadsheetML, delimited text, or another container.
