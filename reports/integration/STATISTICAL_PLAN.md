# Statistical analysis and significance verification plan

## Primary unit and estimands

The biological sample/patient is the unit of inference. Peptide rows are repeated measurements, not independent biological replicates. Each accession is analyzed separately. For genuinely matched control/treated units, exact two-sided McNemar tests use discordant pairs. For explicitly unpaired biological replicates, two-sided Fisher exact tests compare detected/not-detected sample counts. The workflow never creates pairs from replicate labels. Benjamini-Hochberg correction is performed over all tested peptides within accession.

Gene-level detection is computed by collapsing all uniquely mapped peptides from a source gene within each biological sample, then applying the corresponding paired McNemar or unpaired Fisher exact test. BH is applied over genes. Ambiguous multi-gene mappings are excluded from the primary gene test and counted in QC. Pathway over-representation uses genes with positive net paired detection and gene-level q<0.05 against the observed source-gene universe. BH is applied across the prespecified pathway modules.

## What counts as replication

A pathway is a replicated candidate only if (a) it is evaluable in at least two independent accessions; (b) species and HLA class are compatible; (c) biological model and treatment contrast are stated; (d) direction is concordant; (e) it survives within-accession multiple-testing control or a prespecified gene-set test; and (f) no accession is a duplicate export or overlapping cohort. Related PRIDE deposits must be checked for sample overlap before they count as independent.

The cross-study Fisher p-value is a screening summary over accession-level pathway p-values. It does not adjust for heterogeneity, dependence, shared samples, or study selection. It must not be described as a pooled treatment effect or confirmatory meta-analysis. Report number of accessions, per-accession results, and direction separately.

## Sensitivity analyses required before poster claims

1. Exclude mouse and non-cancer studies; then analyze them as mechanistic context separately.
2. Stratify HLA-I and HLA-II; do not combine classes.
3. Repeat with only unambiguous source-gene mappings.
4. Restrict to accessions with validated sample/condition mapping and >=3 biological pairs; report lower-pair analyses as exploratory.
5. Where raw PSM counts permit, rarefy to matched sample depth and rerun repertoire-level summaries.
6. Compare peptide length strata (8-10, 11-12, 13+) and predicted binder strata only when allele-specific HLA assignments are defensible.
7. Use matched RNA/proteome data as a separate evidence layer; do not infer expression from peptide counts.
8. Preserve all negative and null tests; no post hoc module substitution after seeing results.

## Costimulation interpretation

A source-gene peptide enrichment in a costimulation module means only that peptides mapped to those genes are represented in the ligandome. It does not demonstrate surface CD80/CD86/CD40/4-1BB/OX40/ICOS activity or functional T-cell activation. Require orthogonal RNA, surface-protein, ligand/receptor, and functional T-cell evidence for that claim.

## Combination hypotheses

Cross-study effects from separate single-agent studies cannot establish synergy. For a 2x2 design, fit a model with ERAP1i, SUMOi, and ERAP1i:S​​UMOi interaction at the biological-replicate level; predefine the interaction scale and endpoint. A significant interaction, replicated and supported by functional immune assays, is required before claiming synergy. Additive cross-study overlays remain counterfactual hypothesis generation.

## Prespecified legacy analyses

Do not overwrite the PXD085470/PXD056426 exact-permutation result or the TAPBP prespecification. They are distinct analysis families with their own statistics and decision rules. The new accession workflow is an expansion/validation layer, not a silent reanalysis that changes the original estimand.

## True combination experiment

`integration/analysis/factorial_interaction.py` is reserved for a genuine 2x2 ERAP1i x SUMOi experiment. It requires one row per biological sample and at least two biological replicates in each cell, and fits `outcome ~ ERAP1i * SUMOi` with HC3 robust standard errors. The interaction coefficient is defined on the supplied outcome scale; choose and prespecify that scale before inspecting results. Technical replicates must be aggregated first. The script is not applicable to separate ERAP1-only and SUMO-only public studies.
