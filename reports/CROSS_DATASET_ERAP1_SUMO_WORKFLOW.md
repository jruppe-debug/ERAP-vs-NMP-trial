# Cross-dataset ERAP1/SUMO/generic-cancer workflow

## Purpose

This record separates hypothesis generation from an experimentally supported
combination. Public datasets listed below can support cross-study pathway and
repertoire comparisons, but they do not establish ERAP1i + SUMOi synergy or
anti-PD-1 benefit.

## Primary mechanism anchors

- PXD060572: ERAP1 KO and allosteric ERAP1 inhibition in A375 melanoma.
- PXD054491/PXD054494: related ERAP1 study deposits; determine whether these are
  complementary partitions or duplicate exports before weighting them.
- PXD061196: SUMO inhibition, TAP1 preference and immunoproteasome hypothesis.
- PXD066995: NMD inhibition and neoantigen presentation.

The primary 34-accession screen is stored in
`reports/paired_screen/screen.tsv`. It is metadata/patient-pair evidence, not
proof that every row is a human-patient longitudinal study.

## Valid cross-study design

Treat studies as a cross-dataset evidence map:

1. Normalize peptide sequences and 8–12-mer length bins.
2. Preserve gains, losses and retained peptides separately.
3. Apply HLA typing, depth matching and benign-atlas exclusion where possible.
4. Separate HLA-I, HLA-II and uncertain assignments.
5. Estimate treatment contrasts within each study.
6. Stratify by model system, disease, HLA, TMB, HLA-I/B2M status and assay.
7. Test generic cancer module effects across diseases rather than pooling disease
   labels as if they were interchangeable.

Disease should be a modifier/covariance axis, not a reason to discard generic
cancer biology.

## Counterfactual joint-regimen model

No public arm in the 34-accession screen establishes an actual ERAP1i × SUMOi
combination. A cross-study predicted combined arm may be calculated only as
hypothesis generation:

```text
predicted combined effect = ERAP1 study contrast + SUMO study contrast
counterfactual residual = observed combined effect - predicted combined effect
```

The residual is not synergy unless the actual factorial experiment is performed
or a stated external model supplies it.

## Recommended 2 x 2 factorial validation

Use a matched cancer model, HLA-typed where possible:

| ERAP1 | SUMO |
|---|---|
| baseline | baseline |
| inhibited | baseline |
| baseline | inhibited |
| inhibited | inhibited |

Recommended outputs:

- HLA-I immunopeptidomics
- whole proteomics
- RNA/TMB source evidence
- HLA-I/B2M surface abundance
- T-cell recognition or cytokine assay
- optional anti-PD-1 arm in an immunocompetent model
- baseline, treatment and washout/cycling timepoints

Fix HLA genotype, model, dose, exposure time and sampling method before pooling.

## Pathways/modules

| Module | Representative genes/processes |
|---|---|
| trimming | ERAP1, ERAP2 |
| transport | TAP1, TAP2 |
| loading | TAPBP, TAPBPR, CALR, CANX, PDIA3 |
| proteasome | PSMB8/9/10 and immunoproteasome/standard proteasome |
| SUMO | SUMO1/2/3, SAE1/2, UBA2, SUMO targets |
| NMD | SMG1, SMG5/6/7, UPF1/2/3 |
| immune recognition | HLA-I, B2M, TAP1/2, IFN/JAK-STAT |
| generic cancer state | TMB, DNA damage, hypoxia, senescence, ER stress, UPR |
| checkpoint context | PD-L1/HLA-I, infiltration/exhaustion signatures |

A module should be considered supported only if it is reproducible after:

- depth/richness controls;
- HLA composition control;
- benign-atlas exclusion;
- assay/search-engine reconciliation;
- separation of source, processing, transport and presentation effects.

## Greywolf/anti-PD-1 bridge

Greywolf's public GRWD5769 material describes ERAP1 inhibition in combination
with cemiplimab and proposes cycling/two repertoires. ClinicalTrials.gov
NCT06923761 is the public trial anchor. Greywolf public material is
commercial/clinical reporting, not a substitute for repository-level data.

This workflow can test the upstream antigen-repertoire hypothesis, but not
clinical anti-PD-1 synergy without matched biospecimens or clinical response
data.

## Priority drug/reaction overlays

- PXD054097: melanoma BRAF/MEK inhibition and resistance; pSILAC and HLA typing.
- PXD060684: abemaciclib breast-cancer antigen presentation.
- PXD061196: SUMO inhibition and transport/proteasome changes.
- PXD066995: NMD inhibition and neoantigen presentation.
- PXD070941: DMG/GBM targeted therapy.
- PXD061731: H3K27M/KO/IFN glioma context.
- PXD068731: therapy-induced AML presentation; not diagnosis-to-relapse truth.
- PXD055207: hypoxia/autophagy.
- PXD069965/PXD068540: mouse TAPBPR/TAPBPL controls; not TAPBP.

## External overlays

- PRIDE/ProteomeXchange: datasets and SDRF/file metadata.
- TCGA/cBioPortal: mutation, TMB, HLA and disease context.
- CPTAC: matched proteomic context where available.
- GEO/ENA/SRA: matched RNA/sequencing context.
- DepMap: generic cell-line dependencies.
- IEDC/IEDB: epitope/T-cell assay evidence.
- HLA Ligand Atlas 2020.12: benign exclusion.
- STRING/BioGRID: pathway/module context, not causal proof.
- ClinicalTrials.gov: clinical treatment/combination context.

## Novelty standard

The defensible novel result is a prespecified cross-disease, HLA-stratified,
depth-matched mechanism screen followed by a matched 2×2 experiment. A
cross-dataset overlay alone is hypothesis generation.
