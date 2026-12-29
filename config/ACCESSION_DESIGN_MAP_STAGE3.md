# Stage 3 accession design map

This map records the analysis unit and boundaries to preserve. It is not a claim that all study contrasts are statistically comparable.

| Accession | Material | Analysis unit / factors | Key caution |
|---|---|---|---|
| PXD054097 | HLA-I pSILAC immunopeptidomics | Cell line × treatment × resistance state × T1/T2; interpret isotope ratios from sample metadata | Do not treat T1/T2 as biological n until sample_info and publication define them |
| PXD054417 | Panc1 HLA-I DIA-NN | Cytokine × time × input cell amount × replicate | Keep input levels separate; precursor-level report is not a peptide-by-patient matrix |
| PXD054491/494 | ERAP1 HLA-I results | WT / inhibitor / KO arms, merged only within the same publication family | Parts I/II are not independent study replications |
| PXD055207 | HT29 HLA-I | 2×2 normoxia/hypoxia × vehicle/BafA1 | Interaction inference requires biological replication and quantitative condition-level data |
| PXD060572 | A375 whole proteome | Proteome sample/run matched to ERAP1 study conditions | Orthogonal source-protein evidence; not pMHC observations |
| PXD061731 | H3K27M glioma PEAKS | Model/genotype/condition from SDRF + submission form | Map B/K/T/P/U codes; avoid inference from filenames alone |
| PXD066995 | SCLC DirectDIA + PRM | Model × SMG1i × CV setting × sample/run | CV -50/-65 are sensitivity/search settings; `no-rep3` warns about replicate completeness; PRM separate |

## Cross-study unit of evidence

A study/contrast is the replication unit for cross-study inference. Technical runs, fractions, peptide rows, and two deposits from the same publication must not be counted as independent studies. Quantitative effects should be combined only where the underlying contrast, direction and measurement scale are comparable.
