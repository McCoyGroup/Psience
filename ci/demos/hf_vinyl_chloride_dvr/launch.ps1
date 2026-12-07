$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
$demoArguments = $args
$demoVersion = if ($env:DEMO_PYTHON) { $env:DEMO_PYTHON } else { '3.11' }
$demoExisting = $env:DEMO_ENV
function Invoke-Demo($demoPython) {
    & $demoPython (Join-Path $PSScriptRoot '.demo.py') @demoArguments
    exit $LASTEXITCODE
}
$demoCandidates = @('python', 'python3', 'python3.15', 'python3.14', 'python3.13', 'python3.12', 'python3.11')
if ($demoExisting) { $demoCandidates = @((Join-Path $demoExisting 'Scripts\python.exe'), (Join-Path $demoExisting 'python.exe')) + $demoCandidates }
foreach ($demoPython in $demoCandidates) {
    if (Get-Command $demoPython -ErrorAction SilentlyContinue) {
        & $demoPython -c 'import sys; sys.exit(sys.version_info < (3,11))' 2>$null
        if ($LASTEXITCODE -eq 0) { Invoke-Demo $demoPython }
    }
}
if (Get-Command py -ErrorAction SilentlyContinue) {
    $demoPython = & py -3 -c 'import sys; print(sys.executable) if sys.version_info >= (3,11) else sys.exit(1)' 2>$null
    if ($LASTEXITCODE -eq 0) { Invoke-Demo $demoPython }
}
if (Get-Command uv -ErrorAction SilentlyContinue) {
    & uv python install $demoVersion
    if ($LASTEXITCODE -eq 0) {
        $demoPython = & uv python find $demoVersion
        if ($LASTEXITCODE -eq 0) { Invoke-Demo $demoPython }
    }
}
if (Get-Command pixi -ErrorAction SilentlyContinue) {
    $demoPython = & pixi exec --spec "python=$demoVersion" --spec pip -- python -c 'import sys; print(sys.executable)'
    if ($LASTEXITCODE -eq 0) { Invoke-Demo $demoPython }
}
if (Get-Command conda -ErrorAction SilentlyContinue) {
    $demoBootstrap = Join-Path $PSScriptRoot '.demo\bootstrap'
    & conda create --yes --prefix $demoBootstrap "python=$demoVersion" pip
    if ($LASTEXITCODE -eq 0) { Invoke-Demo (Join-Path $demoBootstrap 'python.exe') }
}
$demoTools = Join-Path $PSScriptRoot '.demo\tools'
New-Item -ItemType Directory -Force -Path $demoTools | Out-Null
$demoInstaller = Join-Path $demoTools 'install-uv.ps1'
Invoke-WebRequest -UseBasicParsing 'https://astral.sh/uv/install.ps1' -OutFile $demoInstaller
$env:UV_UNMANAGED_INSTALL = $demoTools
& powershell -NoProfile -ExecutionPolicy Bypass -File $demoInstaller
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
$demoUv = Join-Path $demoTools 'uv.exe'
& $demoUv python install $demoVersion
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
$demoPython = & $demoUv python find $demoVersion
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
$env:PATH = "$demoTools;$env:PATH"
Invoke-Demo $demoPython
