# Execution plan

## Phase 0 — Freeze the original result

- Preserve `reports/AACR_abstract_2027.md`, `reports/AACR_poster_2027.pptx`, PXD085470 caches, existing scripts, and `reports/PRESPEC_TAPBP_2026-12-27.md` unchanged.
- Record `git status`, commit hash, Python/package versions, and SHA256 hashes of input files before each analysis run.
- New analyses write only to `data/processed/` and `reports/integration/`.

## Phase 1 — Metadata triage

- `python integration/run_workflow.py validate-manifest`
- Review all 34 candidate rows in `data/manifests/accession_manifest.tsv`.
- Resolve duplicate/related PRIDE deposits, species, disease, cell model, treatment arms, HLA class/typing, raw/search-result availability and replicate structure.
- Mark each accession eligible, mechanistic-only, contextual, duplicate, or reject in a new reviewed manifest. Do not treat screen score as scientific quality.

## Phase 2 — Pilot adapters

Pilot order: PXD060572 (ERAP1 mechanism), PXD061196 (SUMO mechanism), PXD054097 (BRAF/MEK treatment context). This is a recommended engineering sequence, not a claim that the source data are already locally present. Include PXD085470 only through the original arm-level pipeline unless a valid matched design is independently documented; its WT/KO replicates must not be paired by replicate number merely because the labels match.

For each accession: read paper + SDRF, select search output, map samples, write canonical TSV, run ingest, inspect audit, then analyze only if genuine matched pairs exist. If not paired, retain descriptive/arm-level output and do not force a paired p-value.

## Phase 3 — Independent validation

Prioritize compatible independent studies and avoid double-counting related PXD054491/PXD054494 until sample overlap is ruled out. Treat mouse TAPBPR/TAPBPL accessions as mechanistic controls, not human TAPBP validation. Keep AML, melanoma, glioma and breast-cancer results stratified before testing pan-cancer modules.

## Phase 4 — Poster gates

No new result enters the poster until it has: (1) a frozen input manifest and hashes; (2) accession-level QC; (3) biological-replicate-aware statistic; (4) multiplicity correction; (5) sensitivity analysis; (6) independent replication or explicit exploratory label; (7) null-result reporting; and (8) a figure generated from a committed script.
