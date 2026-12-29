# Stage 6 — 34-accession compatibility and evidence screen

## Purpose

Stage 6 is the accession-level gate before broad differential analysis. It inventories what is actually present locally, profiles candidate peptide/quantitation tables, and combines that with a curated record of published paper claims for the currently characterized first-wave accessions.

**It does not declare differential significance.** A table that looks quantitative is only a candidate until the correct biological samples, treatment groups, replicates, acquisition design, missingness and statistical model are verified.

## Current project status carried into Stage 6

- Stage 2: 34/34 accession inventories; 3,685 file rows and 1,738 SDRF annotation rows.
- Stage 2.1: curated first-wave shortlist: 3,249 candidates across 8 accessions.
- Stage 3: 48 selected files downloaded/profiled; 36 readable tables, 10 non-table files and 2 mislabeled text/Excel cases subsequently handled by the PXD066995 parser.
- Stage 4: adapter/schema groundwork exists; accession-specific joins are not complete for all 34.
- Stage 5: PXD066995 alone has completed exact sample joins: CV -50 and CV -65 each map 6/6 samples (3 control, 3 SMG1i), with zero missing labels and zero nonexact file matches. Long outputs: 71,190 and 32,154 rows respectively.
- PXD054097, PXD054417, PXD054491/494, PXD055207, PXD060572 and PXD061731 have first-wave source files and/or known adapter requirements, but the current status is not equivalent to a completed sample-level differential analysis.

## Install

Unzip this patch into the repository root, preserving folders. It adds files under `integration/` and `jobs/`; it does not overwrite Stage 5 scripts.

## Run (PowerShell, from repository root with .venv active)

```powershell
python integration\stage6\build_stage6_registry.py
python integration\stage6\profile_quant_tables.py
python integration\stage6\build_stage6_screen.py
```

Or run all three:

```powershell
.\jobs\run_stage6_screen.ps1
```

Outputs:

- `reports/integration/stage6/stage6_accession_registry.tsv`
- `reports/integration/stage6/stage6_table_profiles.tsv`
- `reports/integration/stage6/stage6_accession_screen_matrix.tsv`

The registry builder scans `data/` and `reports/` for PXD accession identifiers, including identifiers embedded in text inventory exports. It may discover fewer than 34 if the full Stage-2 accession list exists only in a file outside those folders or in a schema not scanned as text. In that case, add the Stage-2 inventory file path or supply the missing accession IDs in a plain text file in `reports/integration/` and rerun. Do not interpret the discovered count as the total universe until it reconciles to 34.

## Published evidence versus local reproduction

`integration/config/stage6_paper_evidence.tsv` explicitly separates published claims from local reproduction status.

- PXD054097: paper reports significant immunopeptidome changes after BRAF/MEK pathway inhibition and in resistant melanoma cells.
- PXD054491/494: one Stratikos ERAP1 paper family, not two independent replications; paper reports significant immunopeptidome shifts after ERAP1 perturbation.
- PXD054417: HLA-I Panc1 dataset with cytokine-stimulation and depth/fractionation context; differential effects need local audit.
- PXD055207: HT29 2×2 normoxia/hypoxia × vehicle/BafA1 design; analyze factorial effects.
- PXD060572: whole-proteome A375 companion dataset; not an HLA-I peptide-elution dataset.
- PXD061731: PEAKS identification tables; differential status pending sample mapping and quantitative suitability.
- PXD066995: paper reports 1,004 significantly upregulated and 208 downregulated HLA-I peptides in H1048 SMG1i. Local Stage 5 has exact joins but its current detection-prevalence summary does not reproduce the paper's quantitative abundance statistics.

## Statistical and biological guardrails

1. The experimental unit is the biological sample, not the peptide row, PSM, precursor, fraction or technical injection.
2. Preserve the paper's design: pSILAC isotope channels and resistant state (PXD054097); cytokine/time/input-cell-count/fraction metadata (PXD054417); factorial terms (PXD055207); ERAP1 modality (PXD054491/494); CV setting (PXD066995).
3. PXD054491 and PXD054494 are one publication family. PXD060572 is an orthogonal proteome layer, not another immunopeptidome.
4. Distinguish peptide detection/prevalence from quantitative elution/presentation abundance. Do not use total detected peptide counts as a proxy for differential presentation.
5. Do not infer HLA restriction, T-cell immunogenicity, costimulation, pathway causality or combination synergy from peptide-source enrichment alone.
6. Pathway enrichment must use the measurable/detectable source-gene universe for each accession and condition, with accession-specific statistics and multiple-testing correction. Combine effect directions/effect sizes only after compatible estimands are defined; do not pool raw peptide-level p-values across incompatible studies.
7. A paper's reported significance is a literature claim. Mark it separately from a locally reproduced result.

## Next development after the screen

Use the matrix to select adapters in this order: PXD054097 pSILAC; PXD055207 factorial Progenesis; PXD054417 DIA-NN; PXD054491/494 Spectronaut peptide lists; PXD061731 PEAKS; then remaining accessions with actual quantitative HLA-ligand data. Keep PXD060572 as a linked source-proteome covariate and PXD066995 as a quantitative abundance reproduction target.
