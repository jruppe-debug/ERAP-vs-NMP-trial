# First-wave experimental design and analysis map

| Accession | Primary data type | Design to preserve | Role |
|---|---|---|---|
| PXD054097 | pSILAC HLA-I immunopeptidomics | Cell line × treatment × time × resistance state; isotope-labelled treated/control pools | Quantitative treatment-response anchor |
| PXD054417 | DIA-NN HLA-I immunopeptidomics | Cytokine condition × collection time × input cell number × replicate | Low-input assay-depth and cytokine-response validation |
| PXD054491 / PXD054494 | Spectronaut/peptide-list HLA-I immunopeptidomics | ERAP1 WT vs inhibitor vs KO arms; Part I and II remain one publication family | Direct ERAP1 external mechanism extension |
| PXD055207 | HT29 HLA-I immunopeptidomics | 2×2 normoxia/hypoxia × vehicle/BafA1 | Tumor stress/autophagy factorial experiment |
| PXD060572 | A375 whole-proteome | Match the source-proteome contrasts to PXD054491/494 where possible | Orthogonal protein-abundance layer; not pMHC |
| PXD061731 | PEAKS peptide/PSM/protein tables | H3K27M model/genotype/condition, sample/run map | Glioma antigenic-landscape validation |
| PXD066995 | DirectDIA HLA-I immunopeptidomics plus PRM | SCLC model × SMG1i condition × CV setting / replicate; PRM kept separate | NMD/neoantigen supply and validation |

## Candidate cross-pathway hypotheses (not findings)

- **ERAP1 inhibition × NMD inhibition:** NMD inhibition may increase the supply of frameshift-derived peptide sources; ERAP1 perturbation may alter N-terminal trimming of the resulting peptide pool. Test source novelty, HLA binding, and processing dependence. No synergy is established by cross-study overlap.
- **Hypoxia/autophagy blockade × IFN priming:** one arm can preserve/restore surface MHC-I presentation under hypoxic stress while cytokine priming may increase antigen-processing/presentation capacity. Test whether both mechanisms are present in matched contexts before proposing synergy.
- **ERAP1 perturbation × MAPK inhibition:** test whether pathway and peptide-source signatures differ between MAPKi-sensitive and resistant melanoma states; avoid pooling unrelated cell lines.
- **NMD inhibition × ER-stress response:** evaluate whether emergent noncanonical peptide sources and ER-stress/apoptosis pathways co-occur; separate direct NMD effects from general cell death/stress.

## Costimulation evidence boundary

The listed immunopeptidomics data primarily measure HLA-bound peptides. They do not directly demonstrate CD80/CD86, CD28, ICOS, 4-1BB, OX40 or CD40 signaling. Costimulation requires matched transcriptomic, whole-proteome/surface-proteome, flow-cytometry or functional T-cell evidence. Treat it as an orthogonal validation layer, not as something inferred from peptide-source enrichment.
