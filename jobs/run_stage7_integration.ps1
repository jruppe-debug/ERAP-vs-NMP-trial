param(
    [string]$InputZip = "",
    [switch]$SkipTests
)
$ErrorActionPreference = "Stop"
$root = (Get-Location).Path
Write-Host "AACR Stage 7 integration root: $root" -ForegroundColor Cyan

$required = @(
    "data\manifests\accession_manifest.tsv",
    "reports\integration\stage6\stage6_accession_registry.tsv",
    "reports\integration\sdrf_design_rows.tsv",
    "data\downloads\PXD054491\Peptide_List_PartI.txt",
    "data\downloads\PXD054494\Peptide_List_PartII.txt",
    "data\downloads\PXD060572\Stratikos_30431_181224_report.pg_matrix.tsv",
    "data\downloads\PXD060572\Stratikos_30431_181224_report.pr_matrix.tsv"
)
$missing = @($required | Where-Object { -not (Test-Path -LiteralPath (Join-Path $root $_)) })
if ($missing.Count -gt 0 -and $InputZip -and (Test-Path -LiteralPath $InputZip)) {
    Write-Host "Extracting supplied input bundle into the current repository..."
    Expand-Archive -LiteralPath $InputZip -DestinationPath $root -Force
    $missing = @($required | Where-Object { -not (Test-Path -LiteralPath (Join-Path $root $_)) })
}
if ($missing.Count -gt 0) {
    Write-Host "Missing required inputs:" -ForegroundColor Red
    $missing | ForEach-Object { Write-Host "  $_" }
    throw "Stage 7 stopped before analysis. Supply -InputZip or extract AACR_Differential_Screen_Inputs.zip into the repository root."
}

$python = Join-Path $root ".venv\Scripts\python.exe"
if (-not (Test-Path -LiteralPath $python)) { $python = (Get-Command python -ErrorAction Stop).Source }
Write-Host "Python: $python"

if (-not $SkipTests) {
    & $python -c "import numpy,pandas,scipy; print('Dependencies OK:',numpy.__version__,pandas.__version__,scipy.__version__)"
    if ($LASTEXITCODE -ne 0) { throw "Install numpy pandas scipy into the active environment before continuing." }
}

& $python "integration\stage7\run_stage7_integration.py" --root $root
if ($LASTEXITCODE -ne 0) { throw "Stage 7 integration failed. Review the Python traceback above." }

Write-Host "`nStage 7 complete. Key outputs:" -ForegroundColor Green
@(
 "reports\stage7\accession_buildout_ledger.tsv",
 "reports\stage7\34_vs_37_accession_reconciliation.tsv",
 "reports\stage7\ERAP1_all_accession_differential_elution.tsv",
 "reports\stage7\ERAP1_cross_accession_peptide_direction.tsv",
 "reports\stage7\ERAP1_peptide_source_proteome_link.tsv",
 "reports\stage7\STAGE7_RUN_SUMMARY.json"
) | ForEach-Object { if (Test-Path $_) { Write-Host "  $_" } }
