param(
    [Parameter(Mandatory = $true)]
    [ValidateSet("Launch", "Validate", "Setup")]
    [string]$Action
)

$ErrorActionPreference = "Stop"
$root = Split-Path -Parent $MyInvocation.MyCommand.Path
Set-Location -LiteralPath $root

$env:IAS_SPECIES_REGISTRY_PATH = Join-Path $root "iterative_annotation_studio\resources\species_prior\species_registry.tsv"
$env:IAS_DEMO_PROJECT = Join-Path $root "demo\PRPN121_SpeciesPrior_Demo.mnqproj"
$env:PYTHONUTF8 = "1"
$env:PYTHONIOENCODING = "utf-8"

function Test-CompatiblePython {
    param([string]$PythonPath)
    if (-not $PythonPath -or -not (Test-Path -LiteralPath $PythonPath -PathType Leaf)) {
        return $false
    }
    $probe = @"
from iterative_annotation_studio.native_runtime import prepare_native_runtime
prepare_native_runtime(preload_rdkit=True)
import PySide6, numpy, pandas, networkx, joblib, h5py, openpyxl, rdkit, ms_entropy
"@
    $previousErrorPreference = $ErrorActionPreference
    $ErrorActionPreference = "Continue"
    & $PythonPath -c $probe *> $null
    $probeExitCode = $LASTEXITCODE
    $ErrorActionPreference = $previousErrorPreference
    return $probeExitCode -eq 0
}

function Get-CompatiblePython {
    $candidates = [System.Collections.Generic.List[string]]::new()
    $candidates.Add((Join-Path $root ".runtime\env\python.exe"))
    if ($env:PATINA_PYTHON) {
        $candidates.Add($env:PATINA_PYTHON)
    }
    if ($env:CONDA_PREFIX) {
        $candidates.Add((Join-Path $env:CONDA_PREFIX "python.exe"))
    }

    $conda = Get-Command conda -ErrorAction SilentlyContinue
    if ($conda) {
        try {
            $condaJson = (& conda env list --json 2>$null | Out-String | ConvertFrom-Json)
            foreach ($environmentPath in $condaJson.envs) {
                if ((Split-Path -Leaf $environmentPath) -eq "PATINA") {
                    $candidates.Add((Join-Path $environmentPath "python.exe"))
                }
            }
        }
        catch {
            # Continue with the explicit candidates below.
        }
    }

    $pathPython = Get-Command python -ErrorAction SilentlyContinue
    if ($pathPython -and $pathPython.Source) {
        $candidates.Add($pathPython.Source)
    }

    foreach ($candidate in ($candidates | Select-Object -Unique)) {
        if (Test-CompatiblePython -PythonPath $candidate) {
            return $candidate
        }
    }
    return $null
}

function Install-LocalEnvironment {
    $conda = Get-Command conda -ErrorAction SilentlyContinue
    if (-not $conda) {
        throw "The packaged PATINA Python runtime is unavailable and Conda was not found. Restore the complete package, or install Miniforge/Miniconda and run Setup_Demo_Environment.cmd again."
    }

    $environmentPrefix = Join-Path $root ".runtime\env"
    $environmentFile = Join-Path $root "environment.yml"
    $environmentPython = Join-Path $environmentPrefix "python.exe"

    if (Test-Path -LiteralPath $environmentPython) {
        Write-Host "Updating the local demo environment..."
        & conda env update --prefix $environmentPrefix --file $environmentFile --prune --yes
    }
    else {
        Write-Host "Creating the local demo environment. This first-time setup may take several minutes..."
        & conda env create --prefix $environmentPrefix --file $environmentFile --yes
    }
    if ($LASTEXITCODE -ne 0) {
        throw "Conda could not create the demo environment."
    }
    if (-not (Test-CompatiblePython -PythonPath $environmentPython)) {
        throw "The local environment was created, but the application dependency check failed."
    }
    return $environmentPython
}

try {
    if ($Action -eq "Setup") {
        $python = Install-LocalEnvironment
        Write-Host "Environment ready: $python"
        & $python (Join-Path $root "demo_launcher.py") --validate
        exit $LASTEXITCODE
    }

    $python = Get-CompatiblePython
    if (-not $python) {
        throw "No compatible PATINA Python runtime was found. Restore the complete package or run Setup_Demo_Environment.cmd."
    }

    if ($Action -eq "Validate") {
        & $python (Join-Path $root "demo_launcher.py") --validate
        exit $LASTEXITCODE
    }

    $pythonw = Join-Path (Split-Path -Parent $python) "pythonw.exe"
    $executable = if (Test-Path -LiteralPath $pythonw) { $pythonw } else { $python }
    $launcher = Join-Path $root "demo_launcher.py"
    Start-Process -FilePath $executable -ArgumentList @("`"$launcher`"") -WorkingDirectory $root
    Write-Host "PATINA 1.0.0 demo started with: $python"
    exit 0
}
catch {
    Write-Host ""
    Write-Host $_.Exception.Message -ForegroundColor Red
    exit 1
}
