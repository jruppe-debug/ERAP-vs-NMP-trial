# Stage 2 — Select and retrieve published search outputs

The PRIDE inventory stage is complete when each accession has `cache/integration_inventory/<PXD>/file_inventory.json` and (where available) an SDRF. Stage 2 is **not** a bulk download of all files. It creates a reviewable map of candidate result files, preserves the experimental-design rows, and downloads only files a researcher explicitly selects.

## 1. Build review manifests

From the repository root, with `integration/requirements.txt` installed:

```powershell
python integration/staging/build_review_manifests.py
```

Outputs:

- `reports/integration/search_file_review.tsv`: one row per inventoried PRIDE file. `suggested_role` is only a filename-based hint. `selection` defaults to `NO` for every file.
- `reports/integration/accession_inventory_readiness.tsv`: accession-level file counts and inventory status.
- `reports/integration/sdrf_design_rows.tsv`: all downloaded SDRF rows, preserving original columns and values. This file does not infer pairings or control/treatment roles.

## 2. Choose a first integration wave

Use these as review priorities, not automatic eligibility decisions:

| Accession | Reason for review | Key issue to resolve |
|---|---|---|
| PXD060572 | Independent ERAP1 perturbation in A375 | Separate WT, ERAP1-KO and inhibitor contrasts; confirm biological replicates and study-family independence |
| PXD054097 | BRAF/MEK inhibitor melanoma study with SILAC | Identify peptide-level and quantitative SILAC tables; separate parental/resistant models and treatment arms |
| PXD061731 | H3K27M glioma with IFN-gamma and genotype contrasts | Preserve genotype × treatment factorial structure; don't collapse into one treated/control factor |
| PXD066995 | SMG1/NMD inhibition, lung cancer | Map DMSO vs SMG1i replicates; identify peptide/PSM evidence and noncanonical source annotation |
| PXD054417 | Panc1 IFN-gamma context | Identify the search output and replicate/sample structure; confirm source-protein mapping |
| PXD055207 | Hypoxia/autophagy context | Preserve oxygen × compound factors; do not reduce 2-factor design to one contrast |

PXD068731 remains a previously studied paired AML validation. Do not rerun it as a prerequisite to these other accessions. PXD061196 and PXD060684 are currently marked raw-only in the supplied accession screen; stage them for a separate reprocessing track rather than treating them as published search-output-ready.

PXD054491 and PXD054494 should be checked for shared publication, samples, or processed files with each other and PXD060572 before counting them as independent validation.

## 3. Review file roles and choose files

For each priority accession, inspect its project paper/supplement and SDRF. Usually preserve related files together:

- peptide identification table: peptide sequence, sample/run or fraction, score/FDR, protein mapping;
- PSM/spectrum table: peptide-to-spectrum evidence and counts for depth/QC;
- protein table: source-protein/protein-group mapping;
- quantitative table: sample-level abundance, SILAC ratio, or DIA intensity when published;
- search/parameter report: software, database, FDR and processing provenance.

Do not select a `de_novo_only` table as the sole primary evidence unless the paper defines it as the main peptide output. Do not treat protein-level quantities as peptide abundances. Do not merge technical fractions into biological replicates until their sample mapping is verified.

Edit `reports/integration/search_file_review.tsv` using a TSV-aware editor or spreadsheet. Set `selection` to `YES` only for the files you have reviewed. Add a concise `selection_reason`. Never select RAW files in this stage.

## 4. Download selected published outputs

```powershell
python integration/staging/download_selected_files.py
```

This downloads only rows marked `YES`, checks the size against PRIDE metadata, stores them under `data/downloads/<PXD>/`, and refuses RAW instrument files unless the explicit `--allow-raw` flag is supplied. Do not use that flag for Stage 2.

## 5. Build accession-specific canonical tables

For each accession, create an accession adapter profile documenting:

- selected source file(s) and source columns;
- peptide sequence and modification handling;
- source gene/protein mapping and ambiguous mappings;
- sample/run/fraction-to-biological-sample relationship;
- condition factors and intended contrasts;
- abundance type and missingness semantics;
- HLA allele/class provenance;
- PSM/FDR filters and publication provenance.

Only then create `data/raw/<PXD>/peptide_observations.tsv` with the canonical schema described in `integration/README.md`. A generic TSV adapter can rename columns, but cannot decide a scientific mapping or infer factorial design. Use accession-specific code/config for multi-factor experiments.

## 6. QC and accession-first analysis

Run ingestion and analysis separately per contrast/accession. Keep separate outputs for presence/absence and quantitative abundance. Apply PSM rarefaction only when true PSM-level counts are available. For factorial studies, estimate the planned factor effects and interaction explicitly; do not encode two treatment factors as a single treated/control label.

Do not run cross-study enrichment until at least two compatible, independent accession-level result sets are available. The first heatmaps are exploratory. The confirmatory comparison should use pre-specified pathway sets, signed effects, per-study uncertainty, multiple-testing correction and compatible contrasts.
