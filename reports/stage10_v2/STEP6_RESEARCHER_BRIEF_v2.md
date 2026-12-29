# Stage 10 v2 — Phase 6 mechanistic integration

Generated: 2026-12-29T20:22:12.173921+00:00

## Scientific objective

This project integrates the original 34-accession immunopeptidomics program. Its central question is why treatment changes the HLA peptides displayed by a cell: altered peptide detection, altered conditional intensity, altered source-protein abundance, or altered antigen processing.

## NMD sample-level analyses

### CV_-50

- Conditions: ['SMG1i', 'control']
- Peptide-level result rows: 10508
- Unique source-gene effect rows: 4977
- Confirmed pairs: 0
- Contrast: [('control', 'SMG1i')]

### CV_-65

- Conditions: ['SMG1i', 'control']
- Peptide-level result rows: 5001
- Unique source-gene effect rows: 3100
- Confirmed pairs: 0
- Contrast: [('control', 'SMG1i')]

## Statistical tests

- Fisher exact test on unpaired detection prevalence.
- Mann-Whitney U on conditional peptide/gene intensity among detected samples.
- Exact McNemar test on detection only when sample pairs are confirmed.
- Wilcoxon signed-rank on conditional intensity only for confirmed pairs detected in both arms.
- Spearman correlation for concordance across CV settings and ERAP1 accessions.
- Benjamini-Hochberg correction within each experiment, contrast, endpoint, and pathway family.

A non-significant result is not evidence of no biological effect, particularly with small sample counts. Paired tests are not run unless pair IDs are explicitly confirmed.

## Pathway enrichment

- Strict Fisher ORA requires an experimentally measured, contrast-matched detectable source-protein universe.
- If that universe is unavailable, strict ORA is marked NOT TESTED.
- A separate proxy ORA uses observed ligand-source genes as background and must not be described as source-proteome-background enrichment.
- Preranked GSEA-style output uses the observed, unambiguously assigned ligand-source gene list; it is not whole-transcriptome fgsea.

## Cross-CV comparisons

CV -50 and CV -65 are compared for gene- and peptide-level directional concordance. They are settings within one PXD066995 study, not independent publication-level replication.

## ERAP1 correlations

ERAP1 correlations exclude missing/nonfinite effects. No missing effect is imputed as zero. The existing source-protein values are condition-level and not paired to the ligandome samples, so peptide-versus-protein Spearman results remain exploratory.

## Joint NMD x ERAP1 hypothesis

The proposed mechanism is that SMG1/NMD disruption changes the available peptide substrate pool, while ERAP1 changes which substrates survive trimming and HLA loading. The current data are separate studies and cannot estimate a treatment interaction. A same-model 2x2 factorial experiment is required.

## Research validation gates

1. Verify biological sample pairing in the original PXD066995 design.
2. Obtain a matched experimentally detectable source-proteome universe for NMD ORA.
3. Map candidate peptide-source genes to RNA-seq, transcript, splice-junction, and PTC evidence.
4. Verify PXD060572 sample-to-condition labels before using protein effects.
5. Validate HLA restriction and, for priority candidates, T-cell or targeted-MS recognition.

## Output interpretation

- STRICT ORA rows with `NOT_TESTED` are intentionally not p-values.
- PROXY ORA is hypothesis-generating only.
- Paired p-values are blank when pairing is unconfirmed or sample size is insufficient.
- A source-gene annotation is not independent protein abundance.
- The joint NMD x ERAP1 interaction remains untested.

## Summary

- Strict ORA rows: 12
- Proxy ORA rows: 10
- GSEA-style rows: 16
- CV concordance rows: 4
- ERAP1 correlation rows: 5
