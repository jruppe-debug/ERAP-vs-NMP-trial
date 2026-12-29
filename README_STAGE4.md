# AACR Stage 4 — Adapter schema audit and canonical ingestion

This patch extends the Stage 3 repository. Extract it into the same nested repository root; do not replace the project or its `.venv`.

## What is ready

- `profile_diagnostics.py`: isolates profile errors and non-table assets.
- `build_adapter_blueprint.py`: suggests source-column mappings from the 36 readable files. Suggestions are explicitly marked review-required; normalization is disabled in the report.
- `normalize_table.py`: schema-driven normalizer for one reviewed input table. It preserves source rows, row IDs, measurement type, abundance, q-value, PSM count, HLA annotations and design factors. It does not infer condition/sample labels from filenames.
- Tests for conservative mapping and sequence handling.

## Run these next

```powershell
python integration\ingest\profile_diagnostics.py
python integration\ingest\build_adapter_blueprint.py
```

Inspect:

- `reports/integration/profile_error_triage.tsv`
- `reports/integration/adapter_blueprint.tsv`

The two `PROFILE_ERROR` rows must be understood before deciding whether they are essential data tables. `SKIPPED_NON_TABLE` rows such as FASTA, spectral libraries, MGF/MzXML and metadata attachments are expected, not failures.

## Confirm exact schemas before normalizing

Open `adapter_blueprint.tsv`. For each authoritative table, review `candidate_mapping_json` and copy confirmed exact source headers into a mapping JSON file under `config/adapters/`. The DIA-NN example is in `config/adapters/README.md`; its column names are common DIA-NN conventions and must still be checked against the downloaded report.

Example:

```powershell
python integration\ingest\normalize_table.py `
  --input data\downloads\PXD054417\Panc1_HLAp_Small_DIA_DIANN_main_Report.tsv `
  --accession PXD054417 `
  --study-family Panc1_DIA_low_input_2025 `
  --mapping config\adapters\PXD054417_DIANN_reviewed.json `
  --measurement-type precursor_quantity `
  --abundance-unit DIA-NN_precursor_quantity `
  --out data\processed\PXD054417\observations.parquet
```

This command is a template: create the mapping JSON only after confirming exact columns in the profile report. Add an explicit sample-map when run IDs need to be joined to experimental metadata.

## Scientific guardrails

1. Do not treat T1/T2, LC-MS runs, fractions or files as biological replicates without sample-design confirmation.
2. Do not convert binary identification tables into quantitative abundance data.
3. Do not combine pSILAC channels unless the study's isotope-label design has been resolved.
4. Do not treat PXD060572 whole-proteome measurements as pMHC observations.
5. Keep PXD054491 and PXD054494 under one publication-family ID for study-level replication.
6. Keep PXD066995 CV -50/CV -65 discovery conditions separate and PRM in a validation layer.
7. Retain invalid or modified sequence strings in source-row provenance; only sequence-valid rows enter downstream peptide-sequence analyses.
8. No cross-study raw peptide-count pooling. Cross-study synthesis is based on within-study effects/signatures and compatible designs.

## Workflow after Stage 4

Stage 5 will implement and validate accession-specific parsers for (a) annotated pSILAC melanoma, (b) DIA-NN precursor reports, (c) ERAP peptide lists, (d) Progenesis peptide table, (e) PEAKS peptide/PSM/protein tables and (f) DirectDIA pivot reports. It will also keep the A375 whole-proteome matrix in an orthogonal protein-abundance pipeline. Only after those adapters pass format- and design-specific tests should differential presentation and pathway statistics be run.
