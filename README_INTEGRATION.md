# AACR immunopeptidomics expansion — executable workflow

This archive preserves the original PXD085470 ERAP1 paper workflow and adds a separate accession-first integration pipeline for statistical validation, cross-pathway convergence and combination-hypothesis generation.

## What is included

- The original repository, PXD085470 cache, existing analysis scripts, abstract, figure workbook and poster.
- The exact 34-row accession metadata screen copied into `data/manifests/accession_manifest.tsv`.
- A 34-accession reviewer worksheet (`data/manifests/accession_review.tsv`).
- PRIDE inventory/SDRF staging utility; it does not download raw mass-spectrometry files automatically.
- Canonical peptide observation schema, generic TSV mapper, per-accession ingestion/QC and paired peptide/gene analysis.
- Exact paired McNemar or unpaired Fisher testing, optional paired Wilcoxon/unpaired Mann–Whitney abundance tests, BH correction, pathway over-representation against measured source-gene universe, and cross-study screening.
- A prespecified five-pair combination hypothesis slate (ERAP1/SUMO, ERAP1/IFN, presentation/costimulation, senescence/IFN, ERAP1/checkpoint) with explicit evidence labels.
- Notre Dame UGE job scripts, local PowerShell/bash launchers, tests and a synthetic fixture.

## What is deliberately not fabricated

The ZIP did not contain the raw/search-result peptide files for all 34 accessions. The metadata screen alone cannot support peptide-level differential tests. Therefore the new workflow does not invent results, infer treatment labels from accessions, or claim all 34 datasets are ready. You must fetch inventories/SDRFs, review each publication, select the correct search-result tables, and map each dataset into the canonical schema. Raw files are not downloaded by default because some deposits are very large and require study-specific search/processing choices.

## First run

```bash
python -m venv .venv
# Windows PowerShell:
.venv\\Scripts\\Activate.ps1
# Linux / CRC:
# source .venv/bin/activate
pip install -r integration/requirements.txt
python integration/run_workflow.py validate-manifest
pytest -q integration/tests
bash jobs/run_demo.sh
```

The demo is synthetic and only tests the software. Do not cite its p-values as scientific findings.

## Stage the real accessions

1. Review `data/manifests/accession_review.tsv`.
2. Fetch one inventory first: `python integration/fetch_pride_inventory.py --accession PXD060572 --download-sdrf`.
3. Review `cache/integration_inventory/PXD060572/file_inventory.json` and the paper/SDRF. Select the search-result output; do not select raw data without a planned search pipeline.
4. Convert the chosen output to `data/raw/PXD060572/peptide_observations.tsv` using the generic mapper or a dataset-specific adapter.
5. Run `ingest`, inspect `data/processed/PXD060572/ingest_audit.json`, and run `analyze` only if genuine matched biological pairs are documented.
6. Repeat for independent accessions. Run `cross-study` only after at least two accession-level analyses exist.

## Notre Dame CRC

The CRC uses UGE, not Slurm. `jobs/05_inventory_array_uge.sh` stages metadata/SDRF inventories as an array over the 34 IDs; confirm the list and current CRC queue/memory policy before submission. Example:

```bash
qsub jobs/00_setup_crc_env.sh  # wait for completion
qsub jobs/05_inventory_array_uge.sh
qsub -v ACCESSION=PXD060572,INPUT=data/raw/PXD060572/peptide_observations.tsv jobs/10_ingest_one_uge.sh
qsub -v ACCESSION=PXD060572 jobs/20_analyze_one_uge.sh
qsub jobs/30_cross_study_uge.sh
```

The cross-study job should be submitted only after the accession analyses finish. For production, use `-hold_jid` dependencies or submit the final job manually after checking outputs. Confirm the supported shared storage path with CRC; do not assume `/scratch365` remains available.

## Scientific guardrails

- PXD085470/PXD056426 original exact-permutation result and TAPBP prespecification remain separate and unchanged.
- Replicate labels are not matched pairs unless the study design says they are.
- Peptide presence does not equal T-cell immunogenicity; HLA binding prediction does not equal T-cell recognition.
- Costimulation source-peptide enrichment does not establish surface costimulation.
- Cross-study p-value combination is a screening device, not a heterogeneous-effect meta-analysis.
- Separate single-agent studies cannot establish combination synergy. A matched factorial experiment and interaction test are required.

See `integration/README.md`, `reports/integration/STATISTICAL_PLAN.md`, and `reports/integration/EXECUTION_PLAN.md`.
