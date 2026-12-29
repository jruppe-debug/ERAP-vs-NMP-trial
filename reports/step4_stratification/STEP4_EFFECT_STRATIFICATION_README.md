# Step 4 — effect stratification and prioritization

Generated: 2026-12-29T20:30:01.040403+00:00

## Purpose

This stage ranks observed peptide changes while preserving four distinct mechanistic explanations. It is part of the original 34-accession project, not a replacement for the phase-based plan.

## Four effect groups

1. **G1 detection-driven:** the fraction of biological samples with an observed peptide changes.
2. **G2 conditional-intensity-driven:** peptide abundance changes among samples in which the peptide is detected.
3. **G3 source-protein-associated:** peptide and matched source-protein abundance changes are compatible in direction and magnitude.
4. **G4 presentation-specific candidate:** a peptide effect remains after a valid matched source-protein adjustment.

G1 and G2 may co-occur. G3 and G4 require matched source-protein measurements. They are marked not assessable when only source-gene annotation or unpaired companion proteomics is available.

## Effect score

The 0-100 score prioritizes candidates; it is not a significance test or validated biological scale. It combines detection magnitude, conditional intensity magnitude, adjusted statistical support, directional replication, and matched source-protein residual evidence.

Each row includes the available score weight and completeness. Do not compare scores with substantially different completeness without reviewing their component values.

## Current source-protein limitations

- PXD060572 is a whole-proteome companion dataset, but its treatment mapping was not verified in the previous run.
- Stage 7 source-protein adjustments are condition-level and unpaired.
- PXD066995 sample-resolved tables provide source-gene/protein annotations, not independent source-protein abundance measurements.
- Consequently, current records may be stratified into G1/G2, but G3/G4 should remain not assessable until matched data are supplied.

To enable G3/G4, populate `data/reference/matched_source_protein_effects.tsv` using the template created by this stage. Only use `matched_design_confirmed=yes` when the source-protein measurement belongs to a compatible, verified sample design and contrast.

## Current inputs

Experiments represented: PXD054491, PXD054494, PXD066995_CV_-50, PXD066995_CV_-65.
Total effect records: 25696.
Records with matched source-protein effects: 0.
Shared NMD–ERAP1 source genes: 59.

## NMD–ERAP1 interpretation

Shared source genes are hypothesis-generating candidates only. The NMD and ERAP1 datasets are separate studies. Their overlap does not demonstrate a joint perturbation effect or synergy. A same-model factorial experiment is required to test the NMD-by-ERAP1 interaction.

## How to present this

Show the four groups separately. Report effect size, adjusted q, replication status, source-protein evidence status, and score completeness together. Do not present the score alone.

A candidate is stronger when its peptide identity, source gene, transcript origin, source-protein measurement, HLA evidence, and replication all agree.