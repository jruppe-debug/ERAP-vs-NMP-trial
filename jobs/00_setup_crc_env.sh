#!/bin/bash
#$ -N setup_immunopeptidomics
#$ -cwd
#$ -pe smp 1
#$ -l h_vmem=4G
set -euo pipefail
mkdir -p "$HOME/venvs"
python3 -m venv "$HOME/venvs/erap-integration"
source "$HOME/venvs/erap-integration/bin/activate"
python -m pip install --upgrade pip
python -m pip install -r integration/requirements.txt
python -c 'import pandas, scipy, statsmodels; print("Integration environment ready")'
