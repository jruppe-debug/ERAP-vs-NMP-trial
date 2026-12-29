#!/bin/bash
#$ -N factorial_interaction
#$ -cwd
#$ -pe smp 2
#$ -l h_vmem=4G
set -euo pipefail
source "$HOME/venvs/erap-integration/bin/activate"
: "${INPUT:?Set INPUT to the sample-level 2x2 factorial TSV}"
: "${OUTCOME:=outcome}"
python integration/analysis/factorial_interaction.py --input "$INPUT" --outcome "$OUTCOME"
