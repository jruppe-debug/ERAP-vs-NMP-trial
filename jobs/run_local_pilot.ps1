$ErrorActionPreference = 'Stop'
python integration/run_workflow.py validate-manifest
pytest -q integration/tests
Write-Host 'Manifest and synthetic integration tests passed. Add accession-specific canonical TSVs before running ingest/analyze.'
