# AACR Stage 3 — curated download and table profiling

## What this patch does

1. Builds `reports/integration/first_wave_download_manifest.tsv` from the Stage 2/2.1 inventory outputs and the exact filenames in the supplied compact review.
2. Recommends a limited set of published identification/quantification and essential sample metadata files.
3. Defers RAW/PEAK/spectrum files, large optional libraries, native Spectronaut files, and PRM validation until they are demonstrably needed.
4. Downloads only exact filenames in the manifest. The downloader is dry-run by default and requires both `--execute` and `--approve-recommended`.
5. Profiles downloaded tables to produce `reports/integration/downloaded_file_profiles.tsv`, which will guide accession-specific adapters.

## Apply

Extract this ZIP into the existing nested repository root, preserving directory paths.

Run tests:

```powershell
python -m pytest -q integration\tests
```

Build the manifest:

```powershell
python integration\staging\build_stage3_download_manifest.py
```

Review the proposed file list:

```powershell
Import-Csv reports\integration\first_wave_download_manifest.tsv -Delimiter "`t" |
  Group-Object accession, recommendation |
  Select-Object Name, Count | Format-Table -AutoSize
```

Dry run:

```powershell
python integration\download\download_selected_pride_files.py
```

Execute the recommended public-data download (explicit approval and 2 GB safety cap):

```powershell
python integration\download\download_selected_pride_files.py --execute --approve-recommended --max-total-gb 2
```

Profile downloaded tabular files:

```powershell
python integration\ingest\profile_downloaded_files.py
```

## Dependency note

The core downloader needs only the existing pandas environment and Python standard library. Excel profiling requires `openpyxl` for `.xlsx` and `xlrd` for `.xls`:

```powershell
python -m pip install openpyxl xlrd
```

Parquet profiling uses the existing `pyarrow` dependency.

## Important limits

- This stage is acquisition and schema discovery, not biological analysis.
- It does not automatically choose statistical models from filenames.
- `PXD054491` and `PXD054494` remain one ERAP1 publication family.
- `PXD060572` is whole proteome, not immunopeptidomics.
- PXD054097 T1/T2 labels are not assumed to be biological replicates.
- PXD066995 PRM outputs are held out from discovery analysis.
- The PXD055207 four-arm design must be established from the SDRF/paper before interaction testing.
