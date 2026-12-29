#!/bin/bash
#$ -N imuno_analyze
#$ -cwd
#$ -pe smp 4
#$ -l h_vmem=8G
set -euo pipefail
source "$HOME/venvs/erap-integration/bin/activate"
: "${ACCESSION:?Set ACCESSION, e.g. PXD060572}"
python integration/run_workflow.py analyze --accession "$ACCESSION"
