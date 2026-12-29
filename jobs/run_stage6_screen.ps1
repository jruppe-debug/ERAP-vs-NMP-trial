$ErrorActionPreference = 'Stop'
python integration\stage6\build_stage6_registry.py
python integration\stage6\profile_quant_tables.py
python integration\stage6\build_stage6_screen.py
Write-Host "Stage 6 accession compatibility screen complete. Review reports\integration\stage6\stage6_accession_screen_matrix.tsv"
