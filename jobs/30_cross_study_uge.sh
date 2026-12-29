#!/bin/bash
#$ -N imuno_cross
#$ -cwd
#$ -pe smp 2
#$ -l h_vmem=8G
set -euo pipefail
source "$HOME/venvs/erap-integration/bin/activate"
python integration/run_workflow.py cross-study
python integration/run_workflow.py report
