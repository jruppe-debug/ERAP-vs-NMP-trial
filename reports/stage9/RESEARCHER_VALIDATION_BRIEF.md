# Researcher validation brief — AACR cross-accession project

Generated: 2026-12-29T19:35:26.163679+00:00

## Project premise

This project is a phase-based integration of immunopeptidomics datasets, not an ERAP1-only analysis. Its organizing structure remains the canonical 34-accession manifest and the five evidence groups: antigen processing, treatment/immune activation, alternative antigen-presentation mechanisms, immune recognition, and contextual datasets.

The central analytical idea is to decompose an observed peptide change into distinct evidence layers:

1. Detection prevalence across biological samples.
2. Conditional peptide intensity among detected samples.
3. Independently measured source-protein abundance.
4. A source-adjusted peptide effect, calculated only when the measurement design supports a valid adjustment.

This framework avoids treating every peptide increase as increased antigen presentation and avoids interpreting missing source-protein measurements as zero.

## Current computational status

- Stage 7 generated the ERAP1 differential peptide tables and an inhibitor-contrast source bridge.
- Stage 8 verified the 34-accession manifest and audited the source-bridge coverage.
- Stage 9 extends exact-sequence source annotation to ERAP1 KO peptides without transferring inhibitor abundance effects.
- Stage 9 processes the PXD066995 CV -50 and CV -65 sample-resolved tables separately.
- Stage 9 profiles PXD060572 whole-proteome protein groups and prepares a condition mapping template for its 12 apparent biological sample identifiers.

### ERAP1 preliminary audit

- Stage 7 source bridge rows: 1055.
- Stage 7 differential rows: 2110.
- ERAP1 KO differential rows: 1055.
- KO rows receiving same-accession exact-sequence source annotation: 103 (9.8%).

The KO sequence bridge transfers source annotation only. It does not provide KO source-protein abundance or a source-adjusted KO peptide effect.

### PXD060572 whole-proteome companion

- Status: sample_condition_mapping_required.
- Apparent biological sample identifiers: 12.
- Protein-group rows: 9403.
- Sample-level abundance rows: 72929.
- Descriptive condition effect rows: 0.

The raw-file headers identify technical acquisitions but do not establish treatment labels. The sample map must be checked against the study's actual metadata before any condition effect is used. Even after mapping, PXD060572 is not automatically sample-paired to the PXD054491/PXD054494 ligandome experiments.

### PXD066995 SMG1/NMD exploratory screen

- **CV_-50:** 6 biological sample labels; 10508 peptide sequences; 61952 sample-level peptide observations; condition counts: {'SMG1i': 3, 'control': 3}.
- **CV_-65:** 6 biological sample labels; 5001 peptide sequences; 29373 sample-level peptide observations; condition counts: {'SMG1i': 3, 'control': 3}.

The CV experiments are analyzed independently. The script uses the sample-resolved table's FDR flag, q-value <= 0.01, valid sequence flag, and positive quantity to define an observed sample-level peptide record. Multiple qualified precursor rows for the same peptide/sample are summarized by their median quantity rather than summed.

The sample map's pairing label is not confirmed pairing. No paired statistical test or inferential p-value is reported. The output is a descriptive screen for validation priorities.

A source_gene/source_protein value in the DirectDIA peptide table is a reference FASTA annotation. It is not an independent source-protein abundance measurement and does not prove NMD-dependent translation.

## Research novelty and testable hypotheses

### 1. A mechanism-aware peptide presentation decomposition

Test whether treatment-associated HLA ligand changes can be separated into detection, conditional intensity, and source-protein abundance components, and whether a residual peptide effect remains after a design-valid source adjustment.

### 2. NMD-associated antigen substrate generation

Test whether SMG1 inhibition is associated with reproducible changes in the observed HLA ligandome, and whether candidate peptides can be traced to NMD-sensitive transcripts, premature termination codons, altered splice products, or noncanonical ORFs.

The current peptide tables alone cannot establish this mechanism. RNA/splicing evidence, transcript mapping, and independent validation are required.

### 3. Processing versus substrate supply

Compare the ERAP1 processing module with the SMG1/NMD substrate generation module. The scientific question is whether changes in peptide supply and changes in antigen processing create distinguishable ligandome signatures. Cross-study comparisons remain exploratory unless study design and measurement compatibility are demonstrated.

## Questions for Notre Dame and external researchers

1. Are the PXD060572 raw-file triplicates correctly grouped as technical runs nested within the 12 biological samples?
2. What authoritative metadata map assigns the 15476–15487 samples to WT vehicle, inhibitor, and ERAP1 knockout conditions?
3. Does the PXD066995 0.01 FDR flag represent precursor-level identification confidence for each sample, and is the median across qualified precursors the right primary aggregation?
4. Are the CV -50 and CV -65 experiments technically independent screening conditions, and what is the appropriate replicate model?
5. Which RNA-seq or long-read transcript data can verify NMD-sensitive splice/PTC events and map them to the observed peptide sequences?
6. What HLA typing, binding, immunopeptidomics replication, and T-cell functional evidence would be needed before promoting a candidate to an AACR abstract?
7. Which analyses are sufficiently supported for an AACR submission, and which are better separated into a methods/data-resource side project?

## Recommended validation sequence

1. Confirm source metadata and biological sample mapping.
2. Lock the peptide-level FDR and detection definitions.
3. Re-run condition contrasts with a statistician's review of replicate structure and missingness.
4. Join transcript/splicing evidence to the PXD066995 source genes.
5. Verify candidate peptide identity, HLA restriction, and normal-tissue context.
6. Seek independent dataset replication and, where feasible, T-cell or targeted MS validation.

## Submission readiness

This is a researcher-validation package, not a claim that the project is AACR-submission ready. The strongest immediate deliverable is a transparent computational methods and hypothesis-generation workflow. A biological abstract should follow only after sample mapping, replication, transcript/source validation, and candidate-level evidence have been reviewed.

## AML downstream application

The AML-specific two-tier model remains a separate downstream application: IFN-gamma–IFNGR–JAK–STAT1–IRF1–NLRC5 relay attenuation and PRC2/H3K27me3 repression of ligand-source genes. The cross-accession project should inform that model without imposing AML mechanisms on unrelated tumor types.
