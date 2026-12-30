# Stage 7 first-pass linked findings — 2026-12-29

## What was executed
Source archive: `AACR_Differential_Screen_Inputs.zip` (59 entries; 58 files plus directory entry). The input bundle contained the 34-accession manifest, 37-accession Stage 6 registry, 1,738-row SDRF design table, ERAP peptide matrices, and PXD060572 whole-proteome matrices.

### ERAP sample design
Both PXD054491 and PXD054494 resolved to:
- 2 WT vehicle biological samples;
- 2 WT ERAP1 inhibitor biological samples (10 µM compound 3, 6 days);
- 2 ERAP1-KO biological samples;
- 3 technical acquisitions per biological sample.
The clean inhibitor contrast is WT inhibitor vs WT vehicle. KO vs WT vehicle is a separate contrast. No technical acquisition was counted as biological n.

### Differential elution results (exploratory)
Operational detection rule: at least 2 of 3 technical acquisitions with quantity >1 within a biological sample. `1` is provisionally treated as a floor-like quantity; NaN remains missing. Intensities are log2 transformed and median-centered within each technical run before aggregation.

| Accession / contrast | Peptide rows | Gained | Lost | Retained | BH q<0.05 |
|---|---:|---:|---:|---:|---:|
| PXD054491 WT ERAP1i vs WT vehicle | 614 | 22 | 133 | 417 | 0 |
| PXD054494 WT ERAP1i vs WT vehicle | 441 | 29 | 51 | 306 | 0 |
| PXD054491 ERAP1-KO vs WT vehicle | 614 | 44 | 70 | 480 | 0 |
| PXD054494 ERAP1-KO vs WT vehicle | 441 | 41 | 61 | 296 | 0 |

Gained/lost/retained counts are detection-pattern summaries, not significance calls. The exact sample-level permutation tests have only 2 biological samples per arm; the minimum attainable two-sided p-value is coarse, and no peptide passed BH q<0.05.

## The most important linked observation
Across the two WT ERAP1 inhibitor contrasts, 171 exact peptide sequences were shared. Only 78/171 (45.6%) had the same sign of median-centered log2 effect. Spearman correlation of shared-peptide effects was about 0.09.

Interpretation: the two ERAP deposits do not show a simple, strongly concordant peptide-by-peptide inhibitor response in this first-pass normalized analysis. This is a meaningful reproducibility/heterogeneity finding to investigate, not evidence that ERAP1 has no effect. The accessions are a single publication family and must not be called independent paper-level replication. Before mechanistic interpretation, verify floor-value semantics, sample-level scaling, and whether the two exports have additional batch/design differences.

## Source-protein bridge — currently partial
PXD060572 is a whole-proteome companion dataset with 4 WT vehicle and 4 WT inhibitor biological samples (each with 3 technical acquisitions), plus ERAP1-KO samples. Its protein-group matrix was summarized at the biological-sample level and condition-centered. The peptide-level whole-proteome table supports exact sequence matching only; the resulting source-protein bridge covers a small subset of the HLA ligand rows (86 rows in the two ERAP inhibitor contrasts with a source abundance effect available).

This is not a comprehensive HLA-ligand source map. HLA ligands are often non-tryptic and therefore absent from the tryptic whole-proteome peptide table. Add a reviewed UniProt/Ensembl reference FASTA and map each HLA ligand against protein isoforms before claiming source-protein adjustment. Also reconcile sample-family identity before treating PXD060572 as matched at the individual biological-sample level. The current source adjustment is condition-level and cross-accession, not paired.

## Connection to the NMD / SMG1 arm
PXD066995 remains a separate upstream source-generation experiment. Its Stage 5 sample-resolved outputs already exist in the user's repo; this package does not re-run or overwrite them. The next join is:
SMG1i RNA expression / splice junction -> NMD/PTC classification -> ORF -> peptide source protein -> HLA ligand effect.
Use published supplementary Tables S3, S5E and S5F first; raw EGA data remain controlled-access. A cross-study overlay of SMG1i peptide gains with ERAP inhibitor effects can nominate complementary mechanisms, but cannot establish that the combination was tested or synergistic.

## Implication for combination prioritization
SMG1i + ERAP1i remains a mechanistically coherent hypothesis (increase noncanonical source supply upstream, reshape trimming downstream), but the current low ERAP cross-accession direction concordance means it should remain a validation hypothesis rather than a thesis conclusion. The experiment needed is a matched 2×2 vehicle / SMG1i / ERAP1i / combination design with RNA junctions, source protein, HLA-I ligandome, HLA genotype, and functional validation.

## Repository tracking
The 34-row manifest and 37-row Stage 6 registry produce a 37-ID union. `accession_buildout_ledger.tsv` preserves all IDs and separate buildout states. Current detailed integration is strongest for PXD066995 Stage 5 (existing exploratory sample-resolved analysis) and PXD054491/PXD054494 Stage 7 (new exploratory differential screen). Other accessions remain staged for adapter-specific ingestion; they are not mislabeled as analyzed.
