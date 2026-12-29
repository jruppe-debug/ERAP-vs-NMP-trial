#!/usr/bin/env bash
set -euo pipefail
python integration/run_workflow.py ingest --accession DEMO --input integration/tests/fixtures/demo_paired_peptides.tsv
python integration/run_workflow.py analyze --accession DEMO
printf '\nDemo output is in reports/integration/DEMO/. This synthetic data is for software verification only; never cite it as biology.\n'
