# AACR Stage 7 integration buildout (2026-12-29)

This is an additive overlay for the existing ERAP1/AACR repository. It does not replace the existing Stage 2–6 scripts, Stage 5 PXD066995 outputs, PXD085470 prespecification, abstract, or poster.

## Apply to the existing repo (PowerShell)
Run from the repository root (the folder containing `data`, `integration`, `reports`, `jobs`):

```powershell
$zip = Join-Path $env:USERPROFILE "Downloads\AACR-Stage7-Integration-Buildout-2026-12-29.zip"
Expand-Archive -LiteralPath $zip -DestinationPath . -Force
```

If the 59-file input bundle is not already extracted into the repository:

```powershell
$inputs = Join-Path $env:USERPROFILE "Downloads\AACR_Differential_Screen_Inputs.zip"
Expand-Archive -LiteralPath $inputs -DestinationPath . -Force
```

Run the new integration:

```powershell
powershell -ExecutionPolicy Bypass -File .\jobs\run_stage7_integration.ps1
```

If the input data is not extracted yet, pass the archive:

```powershell
powershell -ExecutionPolicy Bypass -File .\jobs\run_stage7_integration.ps1 -InputZip "$env:USERPROFILE\Downloads\AACR_Differential_Screen_Inputs.zip"
```

The script prefers the repository `.venv\Scripts\python.exe`; otherwise it uses `python` on PATH. Required packages: numpy, pandas, scipy.

## What this first integration actually ran
- Parsed the supplied 1,738-row SDRF design table.
- Resolved all 18 ERAP raw acquisitions in each accession to six biological samples (2 WT vehicle, 2 WT inhibitor, 2 ERAP1-KO), each with three technical acquisitions.
- Ingested the 614-row PXD054491 peptide matrix and 441-row PXD054494 matrix.
- Aggregated technical acquisitions within biological samples.
- Treated exact quantity `1` as a floor-like placeholder for the primary intensity analysis; values >1 contribute to intensity, and NaN remains missing.
- Median-centered log2 quantities within each technical run; retained raw detected-only effects as a separate comparison output.
- Calculated sample-level exact permutation intensity p-values and Fisher detection p-values. With n=2 vs 2, these are exploratory and no peptide passed BH q<0.05.
- Joined exact stripped peptide sequences to the PXD060572 whole-proteome peptide table where available. This is a low-coverage, condition-level, cross-accession bridge—not a matched sample-level source adjustment. A reviewed reference FASTA is needed for comprehensive HLA-ligand-to-source-protein mapping.

## First-pass findings — do not overclaim
- PXD054491 WT inhibitor vs WT vehicle: 22 gained, 133 lost, 417 retained (peptide-level detection defined as at least 2 of 3 technical acquisitions >1 in at least one biological sample per group). These are exploratory counts, not statistically significant hits.
- PXD054494 WT inhibitor vs WT vehicle: 29 gained, 51 lost, 306 retained under the same operational definition.
- The two ERAP accessions share 171 exact peptide sequences in the inhibitor contrasts; 78/171 (45.6%) have the same sign of median-centered log2 effect. Spearman correlation of effects is approximately 0.09. This is a warning against claiming simple cross-accession reproducibility; investigate sample/measurement heterogeneity and confirm quantity semantics.
- PXD060572 is whole-proteome context. It is not another HLA-I ligandome. The current exact sequence join is sparse; comprehensive source-gene linking requires reference FASTA mapping and careful sample-family reconciliation.
- The two ERAP accessions belong to one publication family; they are not independent paper-level replication.
- `1` has not yet been proven to mean a specific censoring/floor state by the publication methods. The pipeline labels it floor-like and exports floor fractions so this assumption can be revisited.

## Outputs
See `reports/stage7/`:
- `accession_buildout_ledger.tsv`: living tracker for the 37-ID union, with explicit 34-vs-37 reconciliation and stage statuses.
- `34_vs_37_accession_reconciliation.tsv`: direct manifest/registry comparison.
- `PXD054491_*` and `PXD054494_*`: resolved sample design, biological-sample matrices, sample QC, and differential contrasts.
- `ERAP1_all_accession_differential_elution.tsv`: combined output with accession and contrast retained.
- `ERAP1_cross_accession_peptide_direction.tsv`: matched peptide direction comparison, not a pooled analysis.
- `ERAP1_peptide_source_proteome_link.tsv`: partial exact-sequence bridge to PXD060572 source abundance.
- `PXD060572_gene_source_proteome_effects.tsv`: whole-proteome gene-level condition effects.
- `BUILDOUT_ROADMAP.md`: Stage 7–12 full plan.
- `integration/stage7/config/combination_hypotheses.tsv`: mechanistic combination hypotheses, clearly marked untested.
- `integration/stage7/templates/`: adapter contract and transcript-to-peptide join template.

## Next execution order
1. Confirm ERAP `1` semantics in publication methods / raw export documentation; run floor sensitivity variants.
2. Add reviewed UniProt/Ensembl reference FASTA and generate complete peptide-to-source-gene mappings.
3. Reconcile PXD060572 sample-family design against PXD054491/494 before stronger source-protein adjustment.
4. Implement the full PXD066995 abundance model separately for CV -50 and CV -65, then join published RNA/splicing tables S3/S5E/S5F.
5. Add accession adapters one by one, prioritizing PXD054097 pSILAC, PXD055207 factorial interaction, PXD054417 cytokine/time, PXD061731 PEAKS, PXD068731 paired AraC, and PXD038691 Dx/relapse after data retrieval.
6. Only after those joins, score combination hypotheses and prepare AACR figures.

## Important safety rails
No technical replicate inflation, no zero-imputation of missing values, no pooling of raw p-values across accessions, no claims of immunogenicity or synergy from peptide abundance alone, and no silent replacement of existing prespecified analyses.
