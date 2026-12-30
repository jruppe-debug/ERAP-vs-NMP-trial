# AACR cross-accession buildout — Stage 7 onward

## Operating principle
This is an additive layer over the existing Stage 2–6 workflow and the original PXD085470/ERAP1 work. Never overwrite existing prespecifications, abstracts, or accession-specific outputs. Every result carries accession, study family, contrast, biological sample unit, source file, and mapping status. A database accession is not automatically an independent study or biological replicate.

## Stage 7 — Integration foundation (implemented in this package)
- Reconcile the 34-row curated manifest with the 37-row Stage 6 registry; retain the union and track unmatched accessions.
- Build a living `accession_buildout_ledger.tsv` with separate statuses for inventory, download, sample design, peptide ingestion, differential elution, expression joins, mechanism annotation, cross-accession validation, combination hypotheses, and thesis readiness.
- Resolve ERAP1 SDRF sample IDs and technical runs for PXD054491/PXD054494.
- Aggregate the three technical acquisitions within each biological sample; do not count them as n.
- Keep `1` as a floor-like value pending publisher-method confirmation; compute intensity on values >1 and keep missing values missing.
- Run accession-specific WT inhibitor vs WT DMSO and KO vs WT DMSO contrasts.

## Stage 8 — Complete differential peptide elution across the 34-accession set
For each accession, implement an adapter that emits a common long observation schema:
`accession, study_family, peptide_sequence, modified_sequence, source_gene, source_protein, sample_id, biological_sample_id, raw_file, technical_replicate, condition, treatment, dose, time, cell_line, genotype, HLA_allele, measurement_type, isotope_channel, raw_quantity, normalized_quantity, qvalue, detection, source_file, source_row`.
Keep the accession-specific native output intact alongside the normalized representation.

Contrast rules:
- PXD066995: CV -50 and CV -65 remain separate; use sample-resolved quantities, detection and intensity as distinct outcomes; PRM/targeted validation remains separate from discovery.
- PXD054491 and PXD054494: WT inhibitor vs WT vehicle and KO vs WT vehicle are separate within-accession contrasts. The accessions are one publication family; compare direction/effect size, do not pool them as independent papers.
- PXD054097: pSILAC-aware adapter; preserve isotope channel, time and resistant/sensitive state.
- PXD054417: preserve cytokine, time, cell input and fraction.
- PXD055207: fit the hypoxia × BafA1 interaction from the 2×2 design; do not reduce to one pairwise comparison.
- PXD061731: preserve B/K/T/P/U groups; PSMs are not biological replicates.
- PXD068731: paired within-patient AraC vs untreated; not longitudinal diagnosis/relapse.
- PXD038691: longitudinal AML Dx/relapse only after the quantitative source data are retrieved and exact paired IDs are validated.
- Other accessions: eligibility is decided from the actual sample design and quantitative table, not from accession naming.

## Stage 9 — Differential transcript / source-protein joins
1. Map every eluted peptide to a reviewed reference proteome (UniProt/Ensembl FASTA), preserving multi-mapping, isoform and variant ambiguity. Exact matching to tryptic whole-proteome peptide tables is only a partial bridge; HLA ligands are often non-tryptic.
2. Join peptide source genes to matched RNA/protein measurements at the biological sample/condition level whenever possible. Do not join by accession alone.
3. For PXD060572, the whole-proteome matrix is a companion abundance layer, not an immunopeptidomics matrix. Current exact sequence mapping is partial and condition-level; it is not a paired sample-level adjustment.
4. For PXD066995, connect SMG1i RNA/splicing results to peptide source genes. Start with published Tables S3, S5E and S5F; controlled EGA data EGAS50000002061 / EGAD50000002962 is a separate access-controlled path.
5. Export peptide log2FC, source-gene RNA log2FC, source-protein log2FC, junction/isoform evidence, and a clearly labeled residual/adjusted presentation effect. Only calculate an adjustment where sample/condition matching is defensible.

## Stage 10 — Mechanistic annotation
- NMD: canonical/noncanonical source; exon-junction spanning; intron-retained; frameshift; premature termination codon; NMD-sensitive transcript; cryptic ORF; transcript → ORF → peptide → HLA chain.
- ERAP: peptide length, N-terminal residue, C-terminal residue, trimming susceptibility, HLA allele/motif, inhibitor-vs-KO concordance. A repertoire change is not proof every peptide is a direct ERAP substrate.
- MAPK/IFN: separate source-protein changes from processing/APM changes; retain resistance and time.
- Hypoxia/autophagy: isolate interaction-specific peptide effects from additive main effects.
- Cytokines: preserve cytokine and time, and adjust for input cell count/fraction where available.
- HLA binding prediction is an annotation layer, not proof of immunogenicity.

## Stage 11 — Combination regimen hypothesis generation
Build hypotheses from complementary mechanistic layers, not by pretending separate single-agent studies tested a combination. The hypothesis register is supplied in `config/combination_hypotheses.tsv`.
Prioritize using: reproducible within-accession effect; source-protein-adjusted effect; allele-aware peptide motif/length signature; independent model/accession support; potential antagonism; and an explicit validation design. Synergy requires a real factorial combination experiment and a prespecified interaction model.

## Stage 12 — Cross-study synthesis and AACR outputs
- Compare direction and effect size at accession level; do not pool raw p-values across different platforms/designs.
- Related accessions from the same paper family are not independent paper-level replication.
- Figures: (1) workflow/mechanism; (2) gained/lost/retained peptide map; (3) ERAP inhibitor vs KO length/motif; (4) NMD transcript→junction→ORF→peptide network; (5) hypoxia×autophagy interaction; (6) cross-accession effect-size/direction plot; (7) combination evidence matrix.
- Keep negative/null findings, missingness, sample-size limitations, and unresolved mappings in the poster data package.

## Statistical guardrails
Biological sample/patient is n. Technical acquisitions, PSMs, peptide rows, and repeated instrument injections are not independent biological replicates. Missing values are not zero. The exact value 1 in the ERAP matrices is currently treated as floor-like, not definitively interpreted. With n=2 vs 2, effect sizes and descriptive patterns are exploratory; no BH-significant peptide findings in the current first-pass outputs. Do not call T-cell immunogenicity or synergy from peptide abundance alone.
