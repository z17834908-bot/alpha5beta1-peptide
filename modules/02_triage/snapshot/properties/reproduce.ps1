param(
    [string]$PythonExe = 'python',
    [string]$OutputDir = (Join-Path $PSScriptRoot 'runs/reproduction')
)
$ErrorActionPreference = 'Stop'
$env:PYTHONUTF8 = '1'
& $PythonExe (Join-Path $PSScriptRoot 'scripts/screen_a5b1_stage2.py') `
    --manifest (Join-Path $PSScriptRoot 'data/first_round/campaign_manifest.json') `
    --input-root (Join-Path $PSScriptRoot 'data/first_round') `
    --protocol (Join-Path $PSScriptRoot 'config/a5b1_stage2_review_20261112.json') `
    --output $OutputDir
if ($LASTEXITCODE -ne 0) { throw "Screening failed (exit $LASTEXITCODE)" }
