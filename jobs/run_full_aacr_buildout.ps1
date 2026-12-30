param([switch]$RebuildLegacyStages)
$ErrorActionPreference = "Stop"
$root = (Get-Location).Path
if ($RebuildLegacyStages) {
    $stage5 = Join-Path $root "jobs\run_pxd066995_stage5.ps1"
    $stage6 = Join-Path $root "jobs\run_stage6_screen.ps1"
    if (Test-Path $stage5) {
        Write-Host "Rebuilding existing Stage 5 PXD066995 outputs..."
        & powershell -ExecutionPolicy Bypass -File $stage5
        if ($LASTEXITCODE -ne 0) { throw "Stage 5 failed." }
    } else { Write-Warning "Stage 5 runner not found; preserving existing Stage 5 outputs." }
    if (Test-Path $stage6) {
        Write-Host "Rebuilding Stage 6 registry/screen..."
        & powershell -ExecutionPolicy Bypass -File $stage6
        if ($LASTEXITCODE -ne 0) { throw "Stage 6 failed." }
    } else { Write-Warning "Stage 6 runner not found; preserving existing Stage 6 outputs." }
}
& powershell -ExecutionPolicy Bypass -File (Join-Path $root "jobs\run_stage7_integration.ps1")
if ($LASTEXITCODE -ne 0) { throw "Stage 7 failed." }
Write-Host "AACR integration buildout complete. Review reports\stage7\STAGE7_FIRST_PASS_FINDINGS.md" -ForegroundColor Green
