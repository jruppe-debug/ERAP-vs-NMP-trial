# AACR Stage 5 — PXD066995 sample-resolved DirectDIA integration

This patch advances the project from file parsing/metadata discovery to a sample-resolved long table and CV-stratified exploratory summaries for PXD066995.

## What it does

1. Reads the two already-parsed DirectDIA pivot text tables.
2. Converts the wide per-sample Spectronaut metrics into long format.
3. Joins each pivot sample-column label to `ConditionSetup.Run Label`.
4. Joins `ConditionSetup.File Name` to `file_sample_matching.file name` and checks that `file_sample_matching.sample name` agrees with the Run Label.
5. Retains `EG.Qvalue`, `EG.MeanApexRT`, `EG.TotalQuantity (Settings)`, modified sequence, precursor, gene/protein fields, source row, source filename and CV.
6. Writes separate CV -50 and CV -65 sample-resolved TSV/Parquet outputs and a join audit.
7. Creates exploratory per-peptide detection/abundance summaries with BH correction within each CV.

## Important design safeguards

- CV -50 and CV -65 remain separate. They are not counted as independent biological replicates.
- `bio1`, `bio2`, `bio4` are retained as replicate tags, but this patch does not assume a paired design from a matching token alone.
- The ConditionSetup and file_sample_matching tables are the primary run/sample join for the CV pivot tables.
- SDRF data-file references are written to a separate exact-key cross-check. The script does not force an SDRF join if its file identifiers describe a different acquisition batch.
- q-value <= 0.01 is an explicit annotation flag/default exploratory detection threshold, not a claim that the publication's final FDR policy is 1%.
- The differential outputs are exploratory. Three samples per group per CV provide limited power; do not report a discovery claim from these p-values alone.
- No T-cell immunogenicity or drug synergy is inferred.

## Expected input files

`data/downloads/PXD066995/`:

- `file_sample_matching.csv`
- `H1048_SMG1i_directDIA_CV_-50_no-rep3_ConditionSetup.tsv`
- `H1048_SMG1i_directDIA_CV_-65_no-rep3_ConditionSetup.tsv`

`data/processed/PXD066995/directdia_pivots/`:

- `*CV_-50*Pivot*text_table.tsv`
- `*CV_-65*Pivot*text_table.tsv`

`cache/integration_inventory/PXD066995/` (optional SDRF cross-check):

- `PXD066995_community_annotated.sdrf.tsv`

## Run

From the repository root in the active `.venv`:

```powershell
python -m pytest -q integration\tests
python integration\ingest\build_pxd066995_long.py
python integration\analysis\summarize_pxd066995.py
```

Or run the staged PowerShell sequence:

```powershell
.\jobs\run_pxd066995_stage5.ps1
```

## Outputs

`data/processed/PXD066995/sample_resolved/`:

- `PXD066995_minus50_sample_resolved.tsv` and `.parquet`
- `PXD066995_minus65_sample_resolved.tsv` and `.parquet`
- per-CV sample maps

`reports/integration/`:

- `PXD066995_sample_join_audit.tsv`
- `PXD066995_sdrf_run_crosscheck.tsv` if SDRF is present

`reports/integration/PXD066995_exploratory/`:

- `PXD066995_cv_specific_peptide_effects.tsv`
- `PXD066995_cv_sample_summary.tsv`
- `PXD066995_cross_CV_direction_concordance.tsv` when both CVs have shared peptide effects

## Next evolution after Stage 5

Build the general adapter abstraction around the verified sample-resolved schema, then implement accession-specific adapters for pSILAC annotated peptide files (PXD054097), the ERAP1 peptide lists/Spectronaut results (PXD054491/494), PEAKS (PXD061731), Progenesis (PXD055207), and DIA-NN (PXD054417). Do not meta-analyze until each accession has its own QC, estimand, biological unit and design-aware contrast.
