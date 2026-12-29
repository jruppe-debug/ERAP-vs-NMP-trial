$ErrorActionPreference = "Stop"
python -m pytest -q integration\tests
if ($LASTEXITCODE -ne 0) { throw "Tests failed; stopping Stage 5." }
python integration\ingest\build_pxd066995_long.py
if ($LASTEXITCODE -ne 0) { throw "PXD066995 sample-resolved build failed; inspect join audit." }
python integration\analysis\summarize_pxd066995.py
if ($LASTEXITCODE -ne 0) { throw "PXD066995 exploratory summary failed." }
Write-Host "Stage 5 completed. Review reports/integration/PXD066995_sample_join_audit.tsv and reports/integration/PXD066995_exploratory/" -ForegroundColor Green
