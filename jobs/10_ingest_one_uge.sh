#!/bin/bash
#$ -N imuno_ingest
#$ -cwd
#$ -pe smp 2
#$ -l h_vmem=4G
set -euo pipefail
source "$HOME/venvs/erap-integration/bin/activate"
: "${ACCESSION:?Set ACCESSION, e.g. PXD060572}"
: "${INPUT:?Set INPUT to canonical/native-mapped TSV}"
python integration/run_workflow.py ingest --accession "$ACCESSION" --input "$INPUT"
