#!/bin/bash
#$ -N pride_inventory
#$ -cwd
#$ -t 1-34
#$ -pe smp 1
#$ -l h_vmem=2G
set -euo pipefail
source "$HOME/venvs/erap-integration/bin/activate"
ACC=$(sed -n "${SGE_TASK_ID}p" jobs/accessions_to_stage.txt)
python integration/fetch_pride_inventory.py --accession "$ACC" --download-sdrf
