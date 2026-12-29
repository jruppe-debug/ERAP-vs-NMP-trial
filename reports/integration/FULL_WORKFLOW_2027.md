# AACR 2027 cross-accession workflow — end-to-end execution plan

## Scientific objective

Extend the PXD085470 ERAP1/TAP-axis mechanistic analysis into a cross-study investigation of how antigen-processing perturbations and cancer treatments alter HLA-presented peptide repertoires, source-gene/pathway representation, and potential T-cell recognition. The work is designed to identify **complementary mechanistic hypotheses**, not to infer clinical synergy from observational cross-study overlap.

## Status at the start of Stage 2

- Original PXD085470 analysis, abstract, poster, and TAPBP prespecification preserved.
- Expanded repository and Python environment installed.
- Synthetic paired and unpaired pipeline tests passed in local use; v2 paired-depth tests passed in local use.
- PRIDE inventory manager run by the researcher for all 34 candidate accessions.
- PXD068731 metadata/SDRF retrieved and its prior paired AML analysis exists; it is not a gate for the new cross-accession wave.
- **Not yet complete:** selection of authoritative search outputs, file downloads, accession-specific canonical adapters, new accession QC/analysis, pathway meta-analysis, or new biological poster claims.

## Stage 1 — project and accession discovery (complete)

Preserve the original manuscript-specific analysis. Maintain the 34 accession metadata screen as a candidate universe, not as 34 independent eligible experiments. Record organism, cancer/model, assay, platform, design factors, publication, available search outputs, raw files, and sample annotation availability.

## Stage 2 — search-output selection and study-design harmonization (current)

1. Build `search_file_review.tsv`, one row per PRIDE file, from all local `cache/integration_inventory/<PXD>/file_inventory.json` files.
2. Build `accession_inventory_readiness.tsv` and `sdrf_design_rows.tsv`.
3. For each prioritized accession, inspect the paper/supplement and SDRF to select the authoritative peptide identification table, PSM table, protein mapping table, quantitative table, and search metadata.
4. Record selection rationale and exact source columns. Never auto-select based only on filename.
5. Download only selected publication-supported search outputs. Do not bulk-download RAW files at this stage.
6. Define each accession's contrasts explicitly. Preserve multi-factor designs (e.g. genotype × IFN, oxygen × compound, drug × resistance phenotype) instead of collapsing everything to one treated/control variable.

## Stage 3 — accession-specific canonical adapters

For each accession create a reproducible adapter profile and transform its selected source tables into `data/raw/<PXD>/peptide_observations.tsv` plus, when available, a linked PSM-level table and quantitative abundance table.

Canonical biological observation fields:

- accession, sample_id, run_id, pair_id (only for true matched biological units)
- condition/contrast, original factor labels, individual_id, model, organism, disease
- peptide sequence, modification, peptide length, source protein, source gene, ambiguity flag
- HLA allele/class and provenance
- abundance/value type, PSM count, peptide/protein FDR, search-engine score
- source file, source row/feature ID, processing provenance

Technical runs/fractions are not biological replicates. They should be combined only when documented as the same specimen and only using a prespecified aggregation/detection rule. Retain run-level data for depth/QC.

## Stage 4 — accession-level QC and statistical analysis

Run each accession independently before any cross-study integration.

QC gates:
- Sample/biological replicate map is complete and reconciles to SDRF and publication.
- Species, HLA class, HLA typing, treatment/genotype/timepoint factors are explicit.
- Peptide sequence/modification normalization is documented; ambiguous source mappings remain flagged.
- Search FDR and identification confidence are known.
- PSM depth, unique peptide yield, contaminants/keratins, length distribution, terminal residues and missingness are evaluated.
- Paired studies use patient-level pairs; unpaired studies use biological replicate units; factorial studies preserve all factors and test interactions only where the design supports them.
- PSM rarefaction is used only with actual PSM counts and correct run-to-specimen mapping.

Differential endpoints remain distinct:
1. Presence/absence or detection-frequency differences.
2. Quantitative peptide abundance differences (with appropriate transformations and missingness handling).
3. Peptide repertoire features (length, terminal residues, source protein classes, predicted HLA binding).

Correct each inferential family for multiple testing. Report effect sizes, uncertainty, biological-unit counts and sensitivity analyses. With small n, a lack of peptide-level q<0.05 is not replaced by treating peptide sequences as independent replicates.

## Stage 5 — peptide-to-gene and immune annotation

- Map peptide sequences to source proteins/genes with versioned reference databases.
- Retain one-to-many mappings and noncanonical/cryptic mappings separately.
- Predict HLA binding only when allele provenance is adequate; distinguish prediction from measured binding.
- Annotate known epitopes/T-cell assay evidence using IEDB and other validated references.
- Compare source-gene expression and, where available, total proteome/surface proteome.
- Distinguish an HLA-presented peptide from a functional immunogenic epitope. Presentation alone does not establish T-cell recognition.

## Stage 6 — pathway-level analysis

Run bidirectional pathway tests on treatment-enriched and treatment-depleted source-gene sets. Use an experimentally observable source-gene universe for over-representation analysis. Complement thresholded enrichment with ranked gene-set analysis using signed gene-level effect statistics. Preserve pathway-set provenance/version and correct across the tested pathway family.

Core modules to evaluate include:
- Antigen processing/loading/editing: ERAP1/2, TAP1/2, TAPBP, TAPBPR, B2M, HLA, immunoproteasome.
- IFN/JAK/STAT/NLRC5 and inflammatory response.
- Senescence, DNA damage, apoptosis, hypoxia and ER stress.
- SUMO, NMD, autophagy and alternative peptide supply.
- T-cell costimulation/checkpoint-related pathways.

A peptide derived from CD80/CD86/CD40/ICOSL or another immune regulator is not evidence that costimulatory signaling is activated. Require matched transcript/protein/surface or functional readouts for those claims.

## Stage 7 — cross-study synthesis and validation

Group studies by compatible contrast, organism, HLA class, disease/model, assay and endpoint. Do not pool raw intensities across platforms. Prefer signed effect-size synthesis or random-effects meta-analysis when estimands are genuinely comparable. Show per-study effects and heterogeneity. Use direction replication and pathway-level convergence as secondary evidence when quantitative comparability is limited.

Do not count related PRIDE accessions or multiple arms from the same paper as independent validation until sample/publication/file overlap has been checked. Keep human and mouse evidence separate, and keep cell-line mechanistic evidence separate from patient tumor evidence.

## Stage 8 — combination-hypothesis generation

Construct a mechanism graph from independently supported pathway effects. Candidate pairs include ERAP1 inhibition with IFN priming, SUMO-pathway perturbation, NMD inhibition, chromatin/epigenetic intervention, or a T-cell activation/checkpoint strategy. Rank by:
1. independent evidence for each component;
2. complementary rather than redundant mechanism;
3. reproducible direction across eligible datasets;
4. evidence linking presented peptides to immune recognition;
5. feasibility of a factorial functional test.

Cross-study complementarity is not synergy. Synergy requires a matched factorial experiment with an interaction term on a prespecified endpoint (e.g. peptide-level abundance, surface HLA, T-cell cytokine readout, or tumor killing).

## Stage 9 — AACR figure generation and manuscript/poster claims

Generate figures from versioned analysis tables:
- Study/design evidence matrix.
- Peptide gained/lost/retained and repertoire feature plots per study.
- Bidirectional pathway enrichment dot plots.
- Cross-study signed pathway heatmap.
- Per-study effect forest plots/meta-analysis where appropriate.
- Peptide-source gene overlap/UpSet plots.
- Evidence-graded combination mechanism network.

Every poster figure should include the number of biological units, assay/contrast, effect metric, p/q-value definition, background universe, and sensitivity analysis. Label exploratory, replicated, and functionally validated findings separately.

## Current execution target

Complete Stage 2 for the first wave: PXD061731 (existing parsed search tables are already cached in this repository), PXD060572, PXD054097, PXD066995, PXD054417 and PXD055207. Use the file review manifest to select source files. PXD068731 is retained as an already-studied paired AML comparator, not a prerequisite to Stage 2.
