# Master project outline — canonical scope

The original accession manifest remains the source of truth. The project is a 34-accession, phase-based immunopeptidomics integration effort. Do not silently alter its membership or treat all accessions as equally suitable differential experiments.

## Nine phases

1. **Accession discovery:** Preserve and reconcile the original accession registry.
2. **File selection and design harmonization:** Resolve quantitative files, SDRFs, biological samples, technical runs, controls, arms, and timepoints.
3. **Published-output retrieval:** Prioritize published peptide/protein tables and metadata before raw-data reprocessing.
4. **Format-specific ingestion:** Build format-specific adapters that emit a common schema while retaining original columns and provenance.
5. **Differential presentation:** Separate detection prevalence from conditional intensity and preserve within-study statistical design.
6. **Pathway and mechanism integration:** Connect ligands to source proteins, transcripts, splicing, HLA, processing, and treatment mechanisms.
7. **Cross-study validation:** Compare only compatible assays, contrasts, and measurement endpoints; classify cross-study overlays as exploratory.
8. **Combination discovery:** Develop falsifiable hypotheses from complementary mechanisms; do not infer synergy from cross-study comparisons.
9. **AACR outputs:** Produce traceable figures, tables, candidate lists, methods, and reproducible thesis/conference outputs.

## Five evidence groups

### A. Antigen-processing mechanism

Accessions: PXD060572, PXD054491, PXD054494, PXD069965, PXD068540, PXD056426, PXD085470.

Goal: Determine how peptide trimming, TAP transport, and peptide editing alter the presented repertoire.

### B. Immune activation and treatment response

Accessions: PXD054097, PXD060684, PXD061731, PXD068731, PXD054417.

Goal: Determine which treatment-induced presentation changes reproduce across compatible experiments.

### C. Alternative antigen-presentation mechanisms

Accessions: PXD061196, PXD066995, PXD055207, PXD070941.

Goal: Identify pathways that alter antigen-substrate supply or the machinery that presents peptides.

### D. Immune recognition and antigen validation

Accessions: PXD061178, PXD078553, PXD079436, PXD006939.

Goal: Connect experimentally observed peptides to potential T-cell recognition and functional validation.

### E. Contextual or exploratory datasets

Accessions: PXD058775, PXD062352.

Goal: Provide contextual controls without misrepresenting them as primary cancer-treatment evidence.

## Common mechanistic chain

Antigen-source generation (NMD, alternative splicing, hypoxia, autophagy, treatment-induced transcription)

→ Substrate availability (source-protein abundance, transcript expression, noncanonical ORFs, proteolytic generation)

→ Antigen processing and editing (ERAP1 trimming, TAP transport, TAPBPR/TAPBPL editing, HLA loading)

→ Observed HLA ligandome (MS-confirmed peptide identities, detection, abundance, HLA association)

→ Immune recognition (binding evidence, TCR evidence, functional validation)

## Four distinct peptide-change endpoints

1. Detection prevalence: whether a peptide is detected across biological samples under a prespecified rule.
2. Conditional intensity: abundance changes among samples in which the peptide is quantified.
3. Source-protein abundance: the independently measured change in the protein supplying the peptide.
4. Source-adjusted peptide effect: an explicitly defined estimate of peptide change beyond source-protein abundance, requiring compatible and appropriately matched measurements.

These endpoints must not be collapsed into one up/down label. Missing values are not zero. Detection and intensity can move in opposite directions.

## Evidence and provenance contract

Retain original source columns, files, rows, search-engine details, FASTA versions, and processing versions. Separate MS-observed ligands, RNA-predicted candidates, reference-proteome mappings, HLA-binding predictions, and TCR/functional validation.

RNA supports a possible peptide source; it does not establish that a peptide was observed by mass spectrometry.

Biological samples define biological n. Technical acquisitions and peptide-fragment rows are not additional biological replicates.

## Cross-study comparison rule

Cross-study comparisons are exploratory unless the assay, peptide identity, measurement type, sample design, and biological contrast are sufficiently compatible. Similar directions across studies do not establish synergy or independent replication.

## AML downstream application

The AML two-tier model is a downstream application, not the organizing filter for all 34 accessions. Tier 1 is attenuation of the IFN-gamma–IFNGR–JAK–STAT1–IRF1–NLRC5 relay. Tier 2 is PRC2/H3K27me3 repression of peptide-source genes. Evaluate it using appropriate AML datasets and validated sample links.

Combined IFN-gamma priming plus PRC2/EZH2 inhibition remains a proposed, untested prediction.
