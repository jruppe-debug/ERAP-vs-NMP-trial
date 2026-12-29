# AACR Stage 2.1 — curated first-wave shortlist

This patch merges into the existing v2 repository. It does not replace files, change the original PXD085470 analysis, or download data.

## Why this patch exists

The first Stage 2 inventory builder correctly listed files but its filename-only role suggestions were too conservative for several formats (for example `*.pep.annotated.csv.gz` and DIA-NN `main_Report.tsv`). This patch adds accession-aware interpretation and labels candidate files without auto-selecting them.

## Run

From the nested repository root, with the existing `.venv` active:

```powershell
python -m pytest -q integration\tests
python integration\staging\build_first_wave_shortlist.py
```

Output:

`reports/integration/first_wave_file_shortlist.tsv`

Every row remains `selection=NO`. Review the file and study design before manually changing selection flags. Do not use the shortlist to download RAW or peak/spectrum files as though they were peptide tables.

## Important scientific corrections

- **PXD060572 is A375 whole-proteome data, not the ERAP1 HLA immunopeptidome.** It is an orthogonal source-protein context layer.
- The ERAP1 immunopeptidome portions from the same 2025 Stratikos paper are **PXD054491 and PXD054494**. They constitute one publication family and should not be described as two independent paper-level replications.
- **PXD054097** is pulsed-SILAC quantitative immunopeptidomics. Keep cell line, treatment, resistant state, and time separate. Do not infer biological replicate count from T1/T2 filenames without supplementary sample mapping.
- **PXD054417** is a Panc1 low-input / DIA immunopeptidomics workflow. Keep cytokine condition, time and input cell amount separate. The DIA-NN main report is the key starting point; the spectral library is companion annotation, not another sample matrix.
- **PXD061731** has PEAKS peptide/PSM/protein outputs already present in the original repository cache. Verify provenance and reuse before re-downloading. Map experimental groups from SDRF and submission form.
- **PXD066995** is a 2026 SCLC/NMD-inhibition study. Keep DirectDIA discovery reports distinct from PRM targeted validation. `no-rep3` in file names is a replication warning requiring sample-map review.
- **PXD055207** is an HT29 hypoxia/autophagy experiment. Preserve its four-arm factorial design: normoxia, normoxia+BafA1, hypoxia, hypoxia+BafA1.

## Statistical guardrails

1. Analyze each study within its own experimental design first.
2. The unit of replication is the biological sample, not peptide count, PSM count, technical injection, file count, or fraction count.
3. Do not combine raw peptide intensities across different platforms or search engines.
4. Use each study's measured/detectable background for pathway enrichment.
5. Report emergent and depleted peptide/source-gene pathways separately.
6. Cross-study validation compares harmonized effect directions and pathway-level estimates; meta-analysis only when contrasts are sufficiently comparable.
7. T-cell immunogenicity, costimulation, and treatment synergy require orthogonal evidence. HLA peptide detection alone does not establish them.
