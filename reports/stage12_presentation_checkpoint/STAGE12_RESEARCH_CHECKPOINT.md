# Stage 12 — initial research presentation checkpoint

Generated: 2026-12-29T20:37:21.561218+00:00

## Overall checkpoint

The original 34-accession registry is preserved. The project has completed an initial ERAP1 differential module, an initial PXD066995 sample-resolved NMD module, initial pathway analyses, and a first mechanistic evidence-stratification prototype.

This is a valid researcher-discussion checkpoint, not completion of all 34 accessions or final AACR submission readiness.

## Project coverage

- Canonical accession count: 34.
- Stage 7 differential accessions: PXD054491, PXD054494.

## PXD066995 peptide reconstruction

### CV_-50

- Conditions: ['SMG1i', 'control'].
- Reconstructed peptide records: 10508.
- Detection-driven or mixed records: 92.
- Conditional-intensity-driven or mixed records: 5011.
- Candidate review rows: 5053.

### CV_-65

- Conditions: ['SMG1i', 'control'].
- Reconstructed peptide records: 5001.
- Detection-driven or mixed records: 50.
- Conditional-intensity-driven or mixed records: 2734.
- Candidate review rows: 2755.

## NMD–ERAP1 source-gene overlap

- Any-assignment overlap: 59 genes.
- Overlap with single-gene NMD assignment: 44 genes.

This is a source-gene overlap between separate studies, not evidence of a combined perturbation or mechanistic interaction.

## Stage 11 effect-score caveat

Stage 11 combined heterogeneous peptide- and gene-level records. Its ERAP1 gained/lost labels are categorical statuses, not measured detection-prevalence differences. The effect score is a heuristic and should not be presented as a validated biological score.

Use the independent Stage 12 NMD peptide reconstruction and the ERAP1 categorical audit as separate evidence layers.

## Statistical status

- PXD066995 paired tests remain unavailable until pairing is verified.
- Unpaired tests are exploratory with small sample counts.
- Pathway analysis must be interpreted with its background universe.
- GSEA-style output is not whole-transcriptome fgsea.
- Cross-CV agreement is within one accession, not independent replication.

## Most important missing evidence

- **P1 — PXD060572 treatment mapping:** Authoritative assignments of the 12 apparent biological samples to WT vehicle, WT inhibitor, and KO. Next: Verify study metadata and complete PXD060572_sample_map.tsv; rerun Stage 9 after confirmation.
- **P1 — PXD066995 paired design:** Original study evidence establishing which control and SMG1i samples are genuinely paired. Next: Review the original design; only then complete pairing_overrides.tsv and rerun Stage 10 v2.
- **P1 — NMD transcript and splice origin:** RNA-seq, splice junction, premature termination codon, transcript isoform, or noncanonical ORF evidence. Next: Retrieve matched RNA/transcript data; map candidate peptide source loci and verify treatment-dependent transcript changes.
- **P1 — Matched detectable source-protein universe:** Experimentally detectable source-protein background matched to PXD066995 and the relevant contrast. Next: Obtain a source proteome from the same model/design and populate detectable_source_protein_universe.tsv.
- **P1 — Matched source-protein effects:** Compatible sample-level source-protein measurements for G3/G4 stratification. Next: Populate matched_source_protein_effects.tsv only after confirming sample and contrast compatibility.
- **P2 — HLA typing and allele restriction:** Verified HLA genotype/allotype for the cell model and peptide-to-allele restriction evidence. Next: Retrieve authoritative cell-line HLA typing; run an allele-aware binding analysis as annotation, not proof of presentation.
- **P2 — HLA peptide validation:** Orthogonal targeted MS or T-cell functional evidence for prioritized peptides. Next: Select a small candidate set after source and HLA review; propose PRM or T-cell validation.
- **P2 — Independent replication:** Independent study/model replication under compatible design and measurement. Next: Compare other priority accessions only after harmonizing assay, contrast, and biological replicate structure.
- **P3 — Normal-tissue specificity:** Expression and peptide evidence in relevant normal tissues. Next: Add normal-tissue expression/proteome and HLA ligandome context before calling tumor-specific candidates.
- **P3 — Joint NMD x ERAP1 interaction:** Same-model factorial perturbation with NMD and ERAP1 factors. Next: Propose a 2x2 design with biological replicates and separate detection/intensity models.

## Recommended initial presentation

Present the 34-accession framework, four-part peptide decomposition, ERAP1 processing case study, SMG1/NMD case study, joint hypothesis, and explicit validation gaps.

Do not present the NMD–ERAP1 interaction, G3/G4 residual effects, HLA restriction, or T-cell recognition as established findings.

## Work worth pursuing after the presentation

1. Retrieve matched RNA/splicing/PTC evidence for PXD066995.
2. Confirm PXD060572 treatment labels and source-protein mapping.
3. Obtain an experimentally detectable PXD066995 source-proteome universe.
4. Complete IFN/treatment and hypoxia/autophagy adapters across the remaining priority accessions.
5. Verify HLA typing, allele restriction, and normal-tissue context.
6. Develop the same-model 2x2 NMD x ERAP1 validation experiment.
7. Assemble an Excel workbook, final figures, methods, and conference poster after these validations.