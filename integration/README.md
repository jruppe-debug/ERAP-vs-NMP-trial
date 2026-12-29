# Cross-accession immunopeptidomics integration

This is an executable, conservative extension of the PXD085470 ERAP1/TAP-axis paper workflow. It does **not** claim that all 34 screened accessions have peptide-level files ready, nor that cross-study overlays prove synergy. The source screen is copied verbatim to `data/manifests/accession_manifest.tsv`.

## Evidence contract

* The 34 rows are **metadata-screen candidates**, not 34 validated paired experiments.
* Every accession is analyzed independently first. No raw intensity values are pooled across platforms.
* Biological samples/replicates, not peptide rows, are the experimental units.
* Presence/absence differential analysis uses matched sample pairs and exact McNemar tests per peptide. It is run only when `pair_id` maps one control and one treatment sample.
* Gene-level and pathway-level results are hypothesis-generating unless the pathway reproduces across independent accessions with compatible design, species, disease/model and direction.
* Fisher enrichment uses the accession's observed source-gene universe as background. BH correction is applied within each result family.
* A cross-study Fisher combination is a screen, not a meta-analysis of effect sizes. It does not make heterogeneous accessions exchangeable.
* A cross-study additive prediction is not synergy. Synergy requires a matched factorial experiment (e.g. 2x2 ERAP1i x SUMOi) and an interaction term.

## Canonical input format

One TSV per accession at `data/raw/<PXD>/peptide_observations.tsv` with required columns:

`sample_id, pair_id, condition, peptide, source_gene`

Optional columns: `abundance, hla_allele, hla_class, source_protein, assay, organism, model, replicate_type`.

`condition` must be exactly `control` or `treated`. `pair_id` identifies a genuinely matched biological unit. Do not invent pair IDs for unrelated cell-line replicates. When all pair IDs are blank, the workflow uses independent-sample Fisher exact tests on sample-level detection (minimum two biological samples per arm). When pair IDs are present, it uses exact paired McNemar tests and refuses to silently fall back to unpaired analysis if the matching is incomplete. In both modes, `sample_id` must identify biological samples, not technical runs.

Peptides are normalized to uppercase amino-acid sequence. Modified peptides should be retained in a separate source file and only stripped to base sequence when the modification-aware interpretation is not needed. Ambiguous/multi-gene mappings should be represented as semicolon-delimited genes; the script excludes ambiguous mappings from primary gene-level enrichment and reports their count.

## Local run (PowerShell or bash)

```bash
python -m venv .venv
# Windows: .venv\\Scripts\\activate
# Linux/CRC: source .venv/bin/activate
pip install -r integration/requirements.txt
python integration/run_workflow.py validate-manifest
python integration/run_workflow.py ingest --accession PXD060572 --input data/raw/PXD060572/peptide_observations.tsv
python integration/run_workflow.py analyze --accession PXD060572
python integration/run_workflow.py cross-study
python integration/run_workflow.py report
pytest -q integration/tests
```

`ingest` validates and writes a normalized Parquet file. If `pyarrow` is unavailable it writes TSV instead. It never fetches raw PRIDE files automatically: each accession needs its own file-selection and search-engine-specific adapter/QC review. `integration/adapters/` contains an adapter contract and starter examples, not a universal parser for every vendor format.

## Staged order

1. Run `validate-manifest` and review candidate metadata.
2. Populate `data/raw/<PXD>/peptide_observations.tsv` from the accession's published search output; retain original file and provenance.
3. Run `ingest` and inspect accession QC.
4. Run `analyze` separately for each accession.
5. Run `cross-study` only after at least two independent accession results exist.
6. Review `reports/integration/` and the limitations before adding any result to the AACR poster.

See `reports/integration/EXECUTION_PLAN.md` and `reports/integration/STATISTICAL_PLAN.md`.

## PRIDE inventory staging

After reviewing the manifest, stage project/file inventories and small SDRFs (not raw files):

```bash
python integration/fetch_pride_inventory.py --accession PXD060572 --download-sdrf
```

On CRC, first run `qsub jobs/00_setup_crc_env.sh` and wait for it to finish. Then `qsub jobs/05_inventory_array_uge.sh` submits one task per accession from `jobs/accessions_to_stage.txt`. Confirm the manifest still has 34 rows before submission. The job records PRIDE metadata, file inventory and small SDRFs under `cache/integration_inventory/<PXD>/`; it does not download raw mass-spectrometry files or decide which search output is scientifically valid. Review `data/manifests/accession_review.tsv` and manually select the publication-supported search output before conversion.

## Testing an actual combination

For a real 2x2 factorial experiment, prepare one row per biological sample with `sample_id`, binary `ERAP1i`, binary `SUMOi`, and a prespecified numeric endpoint (e.g. log2-normalized peptide intensity, HLA-I surface MFI, or T-cell cytokine readout). Require at least two biological samples in each of the four cells. Run:

```bash
python integration/analysis/factorial_interaction.py --input data/raw/factorial_erap1_sumo.tsv --outcome log2_intensity --scale log2_normalized_intensity
```

This tests the ERAP1i×SUMOi interaction on that endpoint scale. It does not turn cross-study additive overlays into synergy.
