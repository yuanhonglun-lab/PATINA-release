param(
    [string]$Python = "",
    [string]$Version = "20260715",
    [string]$PinnedScientificBackend = "",
    [string]$PinnedScientificBackendSha256 = "",
    [string]$QualificationManifest = "",
    [string]$RHome = "",
    [bool]$BundleRRuntime = $true,
    [string]$PythonRuntimeSource = "",
    [bool]$BundlePythonRuntime = $true,
    [switch]$Force,
    [switch]$SourceAuditOnly
)

$ErrorActionPreference = "Stop"
$sourceRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$distRoot = Join-Path $sourceRoot "dist"
$packageName = "PATINA_1.0.0_Team_Demo_$Version"
$finalStage = Join-Path $distRoot $packageName
$workspaceRoot = (Resolve-Path (Join-Path $sourceRoot "..\..\..\..")).Path
$stageWorkRoot = Join-Path $workspaceRoot ".portable_build_staging"
$stage = Join-Path $stageWorkRoot $packageName
$archive = Join-Path $distRoot "$packageName.zip"
$archiveHash = "$archive.sha256"
$scientificBackendRelativePath = "iterative_annotation_studio\backends\gork_pipeline_backend.py"
$pinnedScientificBackendPath = ""
$qualificationManifestPath = ""
$teamDemoAssetRoot = Join-Path $sourceRoot "team_demo_assets"
$englishReadmeSource = Join-Path $teamDemoAssetRoot "README_START_HERE_EN.md"
$englishWalkthroughSource = Join-Path $teamDemoAssetRoot "docs\DEMO_WALKTHROUGH_EN.md"
$teamDemoExcludedRelativePaths = @(
    "README_START_HERE_CN.md",
    "README_START_HERE_EN.md",
    "docs/DEMO_WALKTHROUGH_CN.md",
    "docs/DEMO_WALKTHROUGH_EN.md"
)
$teamDemoCopyExcludedRelativePaths = @($teamDemoExcludedRelativePaths) + @(
    "screenshots/real-data-main-window.png"
)

if ([string]::IsNullOrWhiteSpace($PinnedScientificBackend) -xor [string]::IsNullOrWhiteSpace($PinnedScientificBackendSha256)) {
    throw "PinnedScientificBackend and PinnedScientificBackendSha256 must be supplied together."
}
if (-not [string]::IsNullOrWhiteSpace($PinnedScientificBackend)) {
    $pinnedScientificBackendPath = (Resolve-Path -LiteralPath $PinnedScientificBackend).Path
    $expectedPinnedHash = $PinnedScientificBackendSha256.Trim().ToUpperInvariant()
    $actualPinnedHash = (Get-FileHash -LiteralPath $pinnedScientificBackendPath -Algorithm SHA256).Hash.ToUpperInvariant()
    if ($actualPinnedHash -ne $expectedPinnedHash) {
        throw "Pinned scientific backend SHA-256 mismatch: expected $expectedPinnedHash, got $actualPinnedHash"
    }
}
if (-not [string]::IsNullOrWhiteSpace($QualificationManifest)) {
    $qualificationManifestPath = (Resolve-Path -LiteralPath $QualificationManifest).Path
    $qualificationPayload = Get-Content -LiteralPath $qualificationManifestPath -Raw | ConvertFrom-Json
    $qualificationBackendSuffix = $scientificBackendRelativePath.Replace('\', '/').TrimStart('/').ToLowerInvariant()
    $qualificationBackendEntry = @(
        $qualificationPayload.files | Where-Object {
            $normalizedRelativePath = (
                ([string]$_.relative_path).Trim().Replace('\', '/') -replace '/+', '/'
            ).TrimStart('/').ToLowerInvariant()
            $normalizedRelativePath -eq $qualificationBackendSuffix -or
                $normalizedRelativePath.EndsWith(
                    "/$qualificationBackendSuffix",
                    [System.StringComparison]::Ordinal
                )
        }
    )
    if ($qualificationBackendEntry.Count -ne 1) {
        throw "Qualification manifest must contain exactly one scientific backend entry."
    }
    $packageBackendSource = if ([string]::IsNullOrWhiteSpace($pinnedScientificBackendPath)) {
        Join-Path $sourceRoot $scientificBackendRelativePath
    }
    else {
        $pinnedScientificBackendPath
    }
    $packageBackendHash = (Get-FileHash -LiteralPath $packageBackendSource -Algorithm SHA256).Hash.ToUpperInvariant()
    $qualifiedBackendHash = ([string]$qualificationBackendEntry[0].sha256).ToUpperInvariant()
    if ($packageBackendHash -ne $qualifiedBackendHash) {
        throw "Qualification manifest scientific backend SHA-256 mismatch: manifest $qualifiedBackendHash, package source $packageBackendHash"
    }
}

function Assert-SafeOutputPath {
    param([string]$PathToCheck)
    $distFull = [System.IO.Path]::GetFullPath($distRoot).TrimEnd('\') + '\'
    $targetFull = [System.IO.Path]::GetFullPath($PathToCheck)
    if (-not $targetFull.StartsWith($distFull, [System.StringComparison]::OrdinalIgnoreCase)) {
        throw "Refusing to modify a path outside the package dist directory: $targetFull"
    }
}

function Assert-SafeWorkStagePath {
    param([string]$PathToCheck)
    $workRootFull = [System.IO.Path]::GetFullPath($stageWorkRoot).TrimEnd('\') + '\'
    $targetFull = [System.IO.Path]::GetFullPath($PathToCheck)
    if (-not $targetFull.StartsWith($workRootFull, [System.StringComparison]::OrdinalIgnoreCase)) {
        throw "Refusing to modify a path outside the package staging directory: $targetFull"
    }
}

function Get-RelativePath {
    param([string]$BasePath, [string]$TargetPath)
    $baseFull = [System.IO.Path]::GetFullPath($BasePath).TrimEnd('\') + '\'
    $targetFull = [System.IO.Path]::GetFullPath($TargetPath)
    $baseUri = [System.Uri]$baseFull
    $targetUri = [System.Uri]$targetFull
    return [System.Uri]::UnescapeDataString($baseUri.MakeRelativeUri($targetUri).ToString()).Replace('/', '\')
}

function Convert-ToExtendedPath {
    param([Parameter(Mandatory = $true)][string]$PathValue)
    $fullPath = [System.IO.Path]::GetFullPath($PathValue)
    if ($fullPath.StartsWith("\\?\")) {
        return $fullPath
    }
    if ($fullPath.StartsWith("\\")) {
        return "\\?\UNC\" + $fullPath.Substring(2)
    }
    return "\\?\" + $fullPath
}

function Copy-TreeFiltered {
    param(
        [string]$Source,
        [string]$Destination,
        [string[]]$ExcludedRelativePaths = @(),
        [string[]]$ExcludedDirectoryNames = @("__pycache__")
    )
    $sourcePath = (Resolve-Path -LiteralPath $Source).Path
    $excluded = @{}
    foreach ($excludedPath in $ExcludedRelativePaths) {
        $excluded[$excludedPath.Replace('\', '/').ToLowerInvariant()] = $true
    }
    foreach ($file in Get-ChildItem -LiteralPath $sourcePath -Recurse -File) {
        $relative = Get-RelativePath $sourcePath $file.FullName
        $relativeParts = $relative -split '[\\/]'
        if (
            ($relativeParts | Where-Object { $_ -in $ExcludedDirectoryNames }).Count -gt 0 -or
            $file.Extension -in @('.pyc', '.pyo')
        ) {
            continue
        }
        $normalizedRelative = $relative.Replace('\', '/').ToLowerInvariant()
        if ($excluded.ContainsKey($normalizedRelative)) {
            continue
        }
        $target = Join-Path $Destination $relative
        $targetDirectory = Split-Path -Parent $target
        [System.IO.Directory]::CreateDirectory(
            (Convert-ToExtendedPath $targetDirectory)
        ) | Out-Null
        [System.IO.File]::Copy(
            (Convert-ToExtendedPath $file.FullName),
            (Convert-ToExtendedPath $target),
            $true
        )
    }
}

function Resolve-RHome {
    param([string]$RequestedRHome)
    if (-not [string]::IsNullOrWhiteSpace($RequestedRHome)) {
        $resolved = (Resolve-Path -LiteralPath $RequestedRHome).Path
        if (-not (Test-Path -LiteralPath (Join-Path $resolved "bin\Rscript.exe") -PathType Leaf)) {
            throw "RHome does not contain bin\Rscript.exe: $resolved"
        }
        return $resolved
    }
    $candidates = [System.Collections.Generic.List[string]]::new()
    foreach ($base in @("C:\Program Files\R", "C:\Program Files (x86)\R")) {
        if (Test-Path -LiteralPath $base -PathType Container) {
            foreach ($directory in Get-ChildItem -LiteralPath $base -Directory | Sort-Object Name -Descending) {
                if (Test-Path -LiteralPath (Join-Path $directory.FullName "bin\Rscript.exe") -PathType Leaf) {
                    $candidates.Add($directory.FullName)
                }
            }
        }
    }
    $pathRscript = Get-Command Rscript -ErrorAction SilentlyContinue
    if ($pathRscript -and $pathRscript.Source) {
        $binDirectory = Split-Path -Parent $pathRscript.Source
        if ((Split-Path -Leaf $binDirectory) -eq "x64") {
            $binDirectory = Split-Path -Parent $binDirectory
        }
        if ((Split-Path -Leaf $binDirectory) -eq "bin") {
            $candidates.Add((Split-Path -Parent $binDirectory))
        }
    }
    foreach ($candidate in ($candidates | Select-Object -Unique)) {
        if (Test-Path -LiteralPath (Join-Path $candidate "bin\Rscript.exe") -PathType Leaf) {
            return (Resolve-Path -LiteralPath $candidate).Path
        }
    }
    throw "A compatible R installation was not found for the portable runtime."
}

function Copy-MinimumRRuntime {
    param(
        [Parameter(Mandatory = $true)][string]$SourceRHome,
        [Parameter(Mandatory = $true)][string]$DestinationRHome
    )
    New-Item -ItemType Directory -Force -Path $DestinationRHome | Out-Null
    foreach ($directoryName in @("bin", "etc", "modules", "share")) {
        $sourceDirectory = Join-Path $SourceRHome $directoryName
        if (-not (Test-Path -LiteralPath $sourceDirectory -PathType Container)) {
            throw "Required R runtime directory is missing: $sourceDirectory"
        }
        Copy-TreeFiltered $sourceDirectory (Join-Path $DestinationRHome $directoryName)
    }
    foreach ($rootFileName in @("COPYING", "README", "README.md")) {
        $rootFile = Join-Path $SourceRHome $rootFileName
        if (Test-Path -LiteralPath $rootFile -PathType Leaf) {
            Copy-Item -LiteralPath $rootFile -Destination (Join-Path $DestinationRHome $rootFileName)
        }
    }
    $librarySource = Join-Path $SourceRHome "library"
    $libraryDestination = Join-Path $DestinationRHome "library"
    New-Item -ItemType Directory -Force -Path $libraryDestination | Out-Null
    $packages = @(
        "base", "compiler", "datasets", "graphics", "grDevices", "grid",
        "methods", "parallel", "splines", "stats", "stats4", "tools",
        "translations", "utils", "lattice", "Matrix", "Rcpp", "RcppEigen",
        "data.table", "jsonlite", "ranger"
    )
    foreach ($packageName in $packages) {
        $packageSource = Join-Path $librarySource $packageName
        if (-not (Test-Path -LiteralPath $packageSource -PathType Container)) {
            throw "Required R package is missing from the source runtime: $packageName"
        }
        Copy-TreeFiltered $packageSource (Join-Path $libraryDestination $packageName)
    }
    return $packages
}

function Test-BundledRRuntime {
    param(
        [Parameter(Mandatory = $true)][string]$RRuntimeHome,
        [Parameter(Mandatory = $true)][string]$LogPath
    )
    $rscript = Join-Path $RRuntimeHome "bin\Rscript.exe"
    if (-not (Test-Path -LiteralPath $rscript -PathType Leaf)) {
        throw "The staged portable Rscript is missing: $rscript"
    }
    $oldRHome = $env:R_HOME
    $oldRLibs = $env:R_LIBS
    $oldRLibsUser = $env:R_LIBS_USER
    $oldPath = $env:PATH
    try {
        $env:R_HOME = $RRuntimeHome
        $env:R_LIBS = Join-Path $RRuntimeHome "library"
        $env:R_LIBS_USER = $env:R_LIBS
        $env:PATH = (
            (Join-Path $RRuntimeHome "bin\x64") + ";" +
            (Join-Path $RRuntimeHome "bin") + ";" + $oldPath
        )
        $expression = @'
pkgs <- c("data.table","jsonlite","ranger","Rcpp","RcppEigen","Matrix","lattice")
stopifnot(all(vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)))
x <- data.frame(a=c(0,0,1,1,2,2), b=c(0,1,0,1,0,1))
y <- factor(c(0,0,1,1,1,0), levels=c(0,1))
fit <- ranger::ranger(x=x, y=y, probability=TRUE, num.trees=8, num.threads=1, seed=2025)
p <- predict(fit, data=x, num.threads=1)$predictions
stopifnot(is.matrix(p), all(is.finite(p)))
stopifnot(nrow(data.table::data.table(a=1:2)) == 2L)
stopifnot(nzchar(jsonlite::toJSON(list(ok=TRUE), auto_unbox=TRUE)))
cat("BUNDLED_R_SMOKE_OK\n")
cat(
  "BUNDLED_R_VERSION_JSON=",
  jsonlite::toJSON(list(
    r_version=as.character(getRversion()),
    platform=R.version$platform,
    packages=setNames(lapply(pkgs, function(x) as.character(packageVersion(x))), pkgs)
  ), auto_unbox=TRUE),
  "\n",
  sep=""
)
'@
        $logDirectory = Split-Path -Parent $LogPath
        New-Item -ItemType Directory -Force -Path $logDirectory | Out-Null
        $probeScript = Join-Path $logDirectory "bundled_r_smoke.R"
        [System.IO.File]::WriteAllText(
            $probeScript,
            $expression,
            [System.Text.UTF8Encoding]::new($false)
        )
        $previousErrorActionPreference = $ErrorActionPreference
        try {
            $ErrorActionPreference = "Continue"
            $output = & $rscript --vanilla $probeScript 2>&1
            $exitCode = $LASTEXITCODE
        }
        finally {
            $ErrorActionPreference = $previousErrorActionPreference
        }
        $logText = ($output | Out-String)
        $logText | Set-Content -LiteralPath $LogPath -Encoding UTF8
        if ($exitCode -ne 0 -or $logText -notmatch "BUNDLED_R_SMOKE_OK") {
            throw "The staged portable R runtime failed its model smoke test: $logText"
        }
        $versionLine = @(
            $output | ForEach-Object { [string]$_ } |
                Where-Object { $_.StartsWith("BUNDLED_R_VERSION_JSON=") }
        ) | Select-Object -Last 1
        if ([string]::IsNullOrWhiteSpace($versionLine)) {
            throw "Could not read versions from the staged portable R runtime: $logText"
        }
        $versionJson = $versionLine.Substring("BUNDLED_R_VERSION_JSON=".Length)
        return ($versionJson | ConvertFrom-Json)
    }
    finally {
        $env:R_HOME = $oldRHome
        $env:R_LIBS = $oldRLibs
        $env:R_LIBS_USER = $oldRLibsUser
        $env:PATH = $oldPath
    }
}

function Get-BundledProjectMetadata {
    param([string]$ProjectPath)
    Add-Type -AssemblyName System.IO.Compression.FileSystem
    $archiveHandle = [System.IO.Compression.ZipFile]::OpenRead($ProjectPath)
    try {
        $manifestEntry = $archiveHandle.Entries | Where-Object { $_.FullName -eq "manifest.json" } | Select-Object -First 1
        if ($null -eq $manifestEntry) {
            throw "Bundled project does not contain manifest.json: $ProjectPath"
        }
        $reader = [System.IO.StreamReader]::new($manifestEntry.Open())
        try {
            $projectManifest = $reader.ReadToEnd() | ConvertFrom-Json
        }
        finally {
            $reader.Dispose()
        }
    }
    finally {
        $archiveHandle.Dispose()
    }
    if ($projectManifest.format -ne "MolNetQualifierProject") {
        throw "Bundled project has an unsupported format: $($projectManifest.format)"
    }
    $schemaVersion = 0
    if (-not [int]::TryParse([string]$projectManifest.schema_version, [ref]$schemaVersion) -or $schemaVersion -lt 1) {
        throw "Bundled project has an invalid schema_version: $($projectManifest.schema_version)"
    }
    return [PSCustomObject]@{
        schema_version = $schemaVersion
        feature_id_policy = [string]$projectManifest.feature_id_policy
    }
}

function Assert-PackageCacheFree {
    param([string]$PackageRoot)
    $cacheArtifacts = @(
        Get-ChildItem -LiteralPath $PackageRoot -Recurse -Force |
            Where-Object {
                $_.Name -eq "__pycache__" -or
                (-not $_.PSIsContainer -and $_.Extension -in @('.pyc', '.pyo'))
            }
    )
    if ($cacheArtifacts.Count -gt 0) {
        $relativeArtifacts = $cacheArtifacts | ForEach-Object {
            Get-RelativePath $PackageRoot $_.FullName
        }
        throw "Python cache artifacts must not be packaged: $($relativeArtifacts -join ', ')"
    }
}

function Get-BackendContractVersions {
    param(
        [Parameter(Mandatory = $true)][string]$PythonPath,
        [Parameter(Mandatory = $true)][string]$PackageSourceRoot
    )
    # Keep the -c payload on one line and use only single-quoted Python literals.
    # Windows PowerShell 5.1 otherwise rewrites embedded double quotes while
    # constructing the native-process command line.
    $contractReader = "import json, sys; sys.path.insert(0, sys.argv[1]); from iterative_annotation_studio.backend_contract import BACKEND_CONTRACT_VERSION, RESULT_CONTRACT_VERSION; from iterative_annotation_studio.feature_ids import FEATURE_ID_POLICY; from iterative_annotation_studio.services.project_archive import PROJECT_SCHEMA_VERSION; assert isinstance(BACKEND_CONTRACT_VERSION, str) and BACKEND_CONTRACT_VERSION.strip(); assert type(RESULT_CONTRACT_VERSION) is int and RESULT_CONTRACT_VERSION >= 1; assert isinstance(FEATURE_ID_POLICY, str) and FEATURE_ID_POLICY.strip(); assert type(PROJECT_SCHEMA_VERSION) is int and PROJECT_SCHEMA_VERSION >= 1; print(json.dumps({'backend_contract': BACKEND_CONTRACT_VERSION, 'result_contract': RESULT_CONTRACT_VERSION, 'feature_id_policy': FEATURE_ID_POLICY, 'project_schema': PROJECT_SCHEMA_VERSION}))"
    $previousErrorActionPreference = $ErrorActionPreference
    try {
        # PowerShell 5.1 promotes native stderr to an ErrorRecord. Capture it so
        # the explicit exit-code check below owns the fail-closed behavior.
        $ErrorActionPreference = "Continue"
        $contractOutput = & $PythonPath -B -c $contractReader $PackageSourceRoot 2>&1
        $contractExitCode = $LASTEXITCODE
    }
    finally {
        $ErrorActionPreference = $previousErrorActionPreference
    }
    $contractJson = ($contractOutput | Out-String).Trim()
    if ($contractExitCode -ne 0) {
        throw "Could not load backend contract versions (exit code $contractExitCode): $contractJson"
    }
    try {
        $contractPayload = $contractJson | ConvertFrom-Json
    }
    catch {
        throw "Backend contract version reader returned invalid JSON: $contractJson"
    }
    $backendContract = [string]$contractPayload.backend_contract
    $featureIdPolicy = [string]$contractPayload.feature_id_policy
    $resultContract = 0
    $projectSchema = 0
    if ([string]::IsNullOrWhiteSpace($backendContract)) {
        throw "Backend contract version reader returned an empty backend_contract."
    }
    if (-not [int]::TryParse([string]$contractPayload.result_contract, [ref]$resultContract) -or $resultContract -lt 1) {
        throw "Backend contract version reader returned an invalid result_contract: $($contractPayload.result_contract)"
    }
    if ([string]::IsNullOrWhiteSpace($featureIdPolicy)) {
        throw "Backend contract version reader returned an empty feature_id_policy."
    }
    if (-not [int]::TryParse([string]$contractPayload.project_schema, [ref]$projectSchema) -or $projectSchema -lt 1) {
        throw "Backend contract version reader returned an invalid project_schema: $($contractPayload.project_schema)"
    }
    return [PSCustomObject]@{
        backend_contract = $backendContract
        result_contract = $resultContract
        feature_id_policy = $featureIdPolicy
        project_schema = $projectSchema
    }
}

function Assert-EnglishOnlyPackageSources {
    $selectedPackageSources = [System.Collections.Generic.List[object]]::new()
    $excluded = @{}
    foreach ($excludedPath in $teamDemoExcludedRelativePaths) {
        $excluded[$excludedPath.Replace('\', '/').ToLowerInvariant()] = $true
    }

    foreach ($file in Get-ChildItem -LiteralPath $teamDemoAssetRoot -Recurse -File) {
        if ($file.FullName -match '[\\/]__pycache__[\\/]' -or $file.Extension -in @('.pyc', '.pyo')) {
            continue
        }
        $relative = (Get-RelativePath $teamDemoAssetRoot $file.FullName).Replace('\', '/')
        if ($excluded.ContainsKey($relative.ToLowerInvariant())) {
            continue
        }
        $selectedPackageSources.Add([PSCustomObject]@{
            Source = $file.FullName
            Destination = $relative
        })
    }
    $runtimeSource = Join-Path $sourceRoot "iterative_annotation_studio"
    foreach ($file in Get-ChildItem -LiteralPath $runtimeSource -Recurse -File) {
        if ($file.FullName -match '[\\/]__pycache__[\\/]' -or $file.Extension -in @('.pyc', '.pyo')) {
            continue
        }
        $relative = (Get-RelativePath $runtimeSource $file.FullName).Replace('\', '/')
        $plannedSource = $file.FullName
        if (
            -not [string]::IsNullOrWhiteSpace($pinnedScientificBackendPath) -and
            $relative -eq "backends/gork_pipeline_backend.py"
        ) {
            $plannedSource = $pinnedScientificBackendPath
        }
        $selectedPackageSources.Add([PSCustomObject]@{
            Source = $plannedSource
            Destination = "iterative_annotation_studio/$relative"
        })
    }
    $selectedPackageSources.Add([PSCustomObject]@{
        Source = $englishReadmeSource
        Destination = "README_START_HERE.md"
    })
    $selectedPackageSources.Add([PSCustomObject]@{
        Source = $englishWalkthroughSource
        Destination = "docs/DEMO_WALKTHROUGH.md"
    })
    $selectedPackageSources.Add([PSCustomObject]@{
        Source = (Join-Path $sourceRoot "README.md")
        Destination = "docs/TECHNICAL_README.md"
    })
    foreach ($rootFile in @("app.py", "environment.yml", "requirements.txt")) {
        $selectedPackageSources.Add([PSCustomObject]@{
            Source = (Join-Path $sourceRoot $rootFile)
            Destination = $rootFile
        })
    }

    $cjkPattern = '[\u3400-\u4DBF\u4E00-\u9FFF\uF900-\uFAFF]'
    # Python is parsed semantically by audit_team_demo_package_sources.py so
    # comments and docstrings are not mistaken for runtime-facing text.
    $textExtensions = @('.csv', '.cmd', '.json', '.md', '.mgf', '.ps1', '.tsv', '.txt', '.yaml', '.yml')
    foreach ($entry in $selectedPackageSources) {
        if ($entry.Destination -match '(?i)(^|/)[^/]*_(CN|ZH|EN)([_.]|$)') {
            throw "A suffixed localized file is selected instead of a canonical English package path: $($entry.Destination)"
        }
        $extension = [System.IO.Path]::GetExtension($entry.Source).ToLowerInvariant()
        if ($extension -notin $textExtensions) {
            continue
        }
        $text = [System.IO.File]::ReadAllText($entry.Source, [System.Text.UTF8Encoding]::new($false, $true))
        if ($extension -in @('.cmd', '.md', '.ps1', '.txt') -and [regex]::IsMatch($text, $cjkPattern)) {
            throw "CJK text is selected in an English user-facing file: $($entry.Destination)"
        }
    }

    return [PSCustomObject]@{
        ok = $true
        mode = "source_audit"
        documentation_language = "English"
        entry_documents = @("README_START_HERE.md", "docs/DEMO_WALKTHROUGH.md")
        excluded_localized_sources = $teamDemoExcludedRelativePaths
        selected_package_sources = $selectedPackageSources.Count
        opaque_feature_id_literals_allowed = $true
        legacy_rmp_feature_ids = 0
        cjk_user_documents = 0
    }
}

$sourceAudit = Assert-EnglishOnlyPackageSources
if ([string]::IsNullOrWhiteSpace($Python)) {
    $pythonCommand = Get-Command python.exe -ErrorAction SilentlyContinue
    if ($null -eq $pythonCommand -or [string]::IsNullOrWhiteSpace($pythonCommand.Source)) {
        throw "Validation Python was not found. Supply -Python or add python.exe to PATH."
    }
    $Python = $pythonCommand.Source
}
if (-not (Test-Path -LiteralPath $Python -PathType Leaf)) {
    throw "Validation Python was not found: $Python"
}
$contractVersions = Get-BackendContractVersions -PythonPath $Python -PackageSourceRoot $sourceRoot
$sourceAudit | Add-Member -NotePropertyName contract_source -NotePropertyValue "iterative_annotation_studio.backend_contract"
$sourceAudit | Add-Member -NotePropertyName backend_contract -NotePropertyValue $contractVersions.backend_contract
$sourceAudit | Add-Member -NotePropertyName result_contract -NotePropertyValue $contractVersions.result_contract
$sourceAudit | Add-Member -NotePropertyName feature_id_policy -NotePropertyValue $contractVersions.feature_id_policy
$sourceAudit | Add-Member -NotePropertyName supported_project_schema -NotePropertyValue $contractVersions.project_schema
$semanticAuditScript = Join-Path $sourceRoot "tools\audit_team_demo_package_sources.py"
if (-not (Test-Path -LiteralPath $semanticAuditScript -PathType Leaf)) {
    throw "Semantic package source auditor was not found: $semanticAuditScript"
}
$semanticOutput = & $Python $semanticAuditScript --source-root $sourceRoot 2>&1
$semanticExitCode = $LASTEXITCODE
$semanticJson = ($semanticOutput | Out-String).Trim()
try {
    $semanticAudit = $semanticJson | ConvertFrom-Json
}
catch {
    throw "Semantic package source audit returned invalid JSON: $semanticJson"
}
if ([int]$semanticAudit.selected_package_sources -ne [int]$sourceAudit.selected_package_sources) {
    throw "PowerShell and Python package source plans disagree: $($sourceAudit.selected_package_sources) vs $($semanticAudit.selected_package_sources)"
}
$sourceAudit | Add-Member -NotePropertyName python_runtime_audit -NotePropertyValue $semanticAudit
$sourceAudit.ok = [bool]$semanticAudit.ok
if ($SourceAuditOnly) {
    $sourceAudit | ConvertTo-Json -Depth 10 -Compress
    exit $semanticExitCode
}
if ($semanticExitCode -ne 0 -or -not $semanticAudit.ok) {
    throw "Semantic package source audit failed before staging: $semanticJson"
}

New-Item -ItemType Directory -Force -Path $distRoot | Out-Null
New-Item -ItemType Directory -Force -Path $stageWorkRoot | Out-Null
Assert-SafeOutputPath $finalStage
Assert-SafeOutputPath $archive
Assert-SafeOutputPath $archiveHash
Assert-SafeWorkStagePath $stage

if (
    (Test-Path -LiteralPath $stage) -or
    (Test-Path -LiteralPath $finalStage) -or
    (Test-Path -LiteralPath $archive) -or
    (Test-Path -LiteralPath $archiveHash)
) {
    if (-not $Force) {
        throw "Package output already exists. Use -Force only when intentionally rebuilding this version."
    }
    if (Test-Path -LiteralPath $stage) {
        [System.IO.Directory]::Delete((Convert-ToExtendedPath $stage), $true)
    }
    if (Test-Path -LiteralPath $finalStage) {
        [System.IO.Directory]::Delete((Convert-ToExtendedPath $finalStage), $true)
    }
    foreach ($filePath in @($archive, $archiveHash)) {
        if (Test-Path -LiteralPath $filePath) {
            Remove-Item -LiteralPath $filePath -Force
        }
    }
}

New-Item -ItemType Directory -Force -Path $stage | Out-Null
Copy-TreeFiltered (Join-Path $sourceRoot "iterative_annotation_studio") (Join-Path $stage "iterative_annotation_studio")
Copy-TreeFiltered $teamDemoAssetRoot $stage -ExcludedRelativePaths $teamDemoCopyExcludedRelativePaths
Copy-Item -LiteralPath (Join-Path $sourceRoot "THIRD_PARTY.md") -Destination (Join-Path $stage "THIRD_PARTY.md") -Recurse -Force
Copy-Item -LiteralPath (Join-Path $sourceRoot "COMPONENTS.tsv") -Destination (Join-Path $stage "COMPONENTS.tsv") -Recurse -Force
Copy-Item -LiteralPath (Join-Path $sourceRoot "licences") -Destination (Join-Path $stage "licences") -Recurse -Force

if (-not [string]::IsNullOrWhiteSpace($pinnedScientificBackendPath)) {
    Copy-Item -LiteralPath $pinnedScientificBackendPath -Destination (Join-Path $stage $scientificBackendRelativePath) -Force
}
if (-not [string]::IsNullOrWhiteSpace($qualificationManifestPath)) {
    $qualificationDirectory = Join-Path $stage "qualification"
    New-Item -ItemType Directory -Force -Path $qualificationDirectory | Out-Null
    Copy-Item -LiteralPath $qualificationManifestPath -Destination (Join-Path $qualificationDirectory "scientific_source_freeze.json")
}

New-Item -ItemType Directory -Force -Path (Join-Path $stage "docs") | Out-Null
Copy-Item -LiteralPath $englishReadmeSource -Destination (Join-Path $stage "README_START_HERE.md")
Copy-Item -LiteralPath $englishWalkthroughSource -Destination (Join-Path $stage "docs\DEMO_WALKTHROUGH.md")

Copy-Item -LiteralPath (Join-Path $sourceRoot "app.py") -Destination (Join-Path $stage "app.py")
Copy-Item -LiteralPath (Join-Path $sourceRoot "environment.yml") -Destination (Join-Path $stage "environment.yml")
Copy-Item -LiteralPath (Join-Path $sourceRoot "requirements.txt") -Destination (Join-Path $stage "requirements.txt")
Copy-Item -LiteralPath (Join-Path $sourceRoot "README.md") -Destination (Join-Path $stage "docs\TECHNICAL_README.md")

$bundledPython = $null
if ($BundlePythonRuntime) {
    $pythonRuntimeRoot = if ([string]::IsNullOrWhiteSpace($PythonRuntimeSource)) {
        Split-Path -Parent (Resolve-Path -LiteralPath $Python).Path
    }
    else {
        (Resolve-Path -LiteralPath $PythonRuntimeSource).Path
    }
    $pythonRuntimeExecutable = Join-Path $pythonRuntimeRoot "python.exe"
    if (-not (Test-Path -LiteralPath $pythonRuntimeExecutable -PathType Leaf)) {
        throw "PythonRuntimeSource does not contain python.exe: $pythonRuntimeRoot"
    }
    $stagedPythonRuntime = Join-Path $stage ".runtime\env"
    Copy-TreeFiltered `
        $pythonRuntimeRoot `
        $stagedPythonRuntime `
        -ExcludedDirectoryNames @("__pycache__", "conda-meta", "test", "tests")
    $stagedPython = Join-Path $stagedPythonRuntime "python.exe"
    if (-not (Test-Path -LiteralPath $stagedPython -PathType Leaf)) {
        throw "The staged Python runtime is missing python.exe."
    }
    $pythonVersion = (& $stagedPython -B -c "import json, platform, sys; print(json.dumps({'version': platform.python_version(), 'executable': sys.executable}))" | Out-String).Trim() | ConvertFrom-Json
    if ($LASTEXITCODE -ne 0) {
        throw "The staged Python runtime could not start from its portable location."
    }
    $bundledPython = $pythonVersion
}

$bundledRInfo = $null
$bundledRPackages = @()
$bundledRRuntimeHome = Join-Path $stage "runtime\R"
if ($BundleRRuntime) {
    $resolvedRHome = Resolve-RHome $RHome
    $bundledRPackages = @(Copy-MinimumRRuntime $resolvedRHome $bundledRRuntimeHome)
    $bundledRInfo = Test-BundledRRuntime `
        -RRuntimeHome $bundledRRuntimeHome `
        -LogPath (Join-Path $stage "validation\bundled_r_smoke.log")
}

@"
PATINA 1.0.0 Team Demo
Build: $Version
Backend contract: $($contractVersions.backend_contract)
Result contract: $($contractVersions.result_contract)
Relational profile: NTD32-WT2-final-abundance-v1
Bundled R runtime: $BundleRRuntime
Bundled Python runtime: $BundlePythonRuntime
Scope: Interactive precomputed real-data review demo
Distribution: Academic Research and Evaluation License 1.0
"@ | Set-Content -LiteralPath (Join-Path $stage "VERSION.txt") -Encoding UTF8

$env:IAS_BACKEND_LOG_LEVEL = "ERROR"
$validationPython = if ($BundlePythonRuntime) {
    Join-Path $stage ".runtime\env\python.exe"
}
else {
    $Python
}
if ($BundleRRuntime) {
    $previousLocation = Get-Location
    try {
        Set-Location -LiteralPath $stage
        $relationalRuntimeOutput = & $validationPython -B -m iterative_annotation_studio.tools.portable_relational_runtime_probe --package-root $stage
        if ($LASTEXITCODE -ne 0) {
            throw "The staged Relational workflow/runtime integration probe failed."
        }
        New-Item -ItemType Directory -Force -Path (Join-Path $stage "validation") | Out-Null
        $relationalRuntimeOutput | Set-Content -LiteralPath (Join-Path $stage "validation\portable_relational_runtime.json") -Encoding UTF8
    }
    finally {
        Set-Location -LiteralPath $previousLocation
    }
}
$validationOutput = & $validationPython -B (Join-Path $stage "demo_launcher.py") --validate
if ($LASTEXITCODE -ne 0) {
    $validationOutput | Set-Content -LiteralPath (Join-Path $stage "VALIDATION_REPORT.json") -Encoding UTF8
    throw "Staged-package validation failed."
}
$validationOutput | Set-Content -LiteralPath (Join-Path $stage "VALIDATION_REPORT.json") -Encoding UTF8
Assert-PackageCacheFree $stage

$registryPath = Join-Path $stage "iterative_annotation_studio\resources\species_prior\species_registry.tsv"
$priorDbPath = Join-Path $stage "iterative_annotation_studio\resources\species_prior\plant_occurrence_prior.sqlite"
$brandPngPath = Join-Path $stage "iterative_annotation_studio\resources\molnet_qualifier.png"
$brandIcoPath = Join-Path $stage "iterative_annotation_studio\resources\molnet_qualifier.ico"
$scientificBackendPath = Join-Path $stage $scientificBackendRelativePath
$scientificBackendHash = (Get-FileHash -LiteralPath $scientificBackendPath -Algorithm SHA256).Hash
$packagedQualificationManifestPath = Join-Path $stage "qualification\scientific_source_freeze.json"
$projectPath = Join-Path $stage "demo\PRPN121_SpeciesPrior_Demo.mnqproj"
$bundledProjectMetadata = Get-BundledProjectMetadata $projectPath
$bundledProjectSchema = [int]$bundledProjectMetadata.schema_version
$bundledProjectFeatureIdPolicy = [string]$bundledProjectMetadata.feature_id_policy
$supportedProjectSchema = [int]$contractVersions.project_schema
if ($bundledProjectSchema -gt $supportedProjectSchema) {
    throw "Bundled project schema $bundledProjectSchema exceeds supported schema $supportedProjectSchema."
}
$manifest = [ordered]@{
    package_name = $packageName
    package_version = $Version
    built_at = (Get-Date).ToString("s")
    app_name = "PATINA 1.0.0"
    backend_contract = $contractVersions.backend_contract
    bundled_project_schema = $bundledProjectSchema
    supported_project_schema = $supportedProjectSchema
    result_contract = $contractVersions.result_contract
    feature_id_policy = $contractVersions.feature_id_policy
    bundled_project_feature_id_policy = $bundledProjectFeatureIdPolicy
    bundled_project_policy_migration_pending = $bundledProjectFeatureIdPolicy -ne $contractVersions.feature_id_policy
    interface_language = "English"
    documentation_language = "English"
    entry_documents = @("README_START_HERE.md", "docs/DEMO_WALKTHROUGH.md")
    scope = "portable desktop application with packaged rerun engine and precomputed review project; scientific inputs supplied separately"
    distribution = "Academic Research and Evaluation License 1.0"
    portable_python = [ordered]@{
        included = [bool]$BundlePythonRuntime
        executable = $(if ($BundlePythonRuntime) { ".runtime/env/python.exe" } else { $null })
        version = $(if ($null -ne $bundledPython) { [string]$bundledPython.version } else { $null })
        smoke_test = $(if ($BundlePythonRuntime) { "passed" } else { "not_run" })
    }
    complete_backend_rerun_included = $true
    complete_backend_rerun_scope = "Application code plus portable Python/R execution environment; user scientific inputs and PRPN_DB_v26.07.22_candidate are required."
    external_backend_requirement = "Scientific input data and PRPN_DB_v26.07.22_candidate (database files are not duplicated in the application archive)"
    external_data_requirement = "User scientific input files and PRPN_DB_v26.07.22_candidate"
    scientific_backend = [ordered]@{
        path = $scientificBackendRelativePath.Replace('\', '/')
        sha256 = $scientificBackendHash
        source_mode = $(
            if ([string]::IsNullOrWhiteSpace($pinnedScientificBackendPath)) { "working_tree" }
            elseif ([string]::IsNullOrWhiteSpace($qualificationManifestPath)) { "pinned_source" }
            else { "pinned_qualified_source" }
        )
        qualification_manifest = $(if (Test-Path -LiteralPath $packagedQualificationManifestPath) { "qualification/scientific_source_freeze.json" } else { $null })
        qualification_manifest_sha256 = $(if (Test-Path -LiteralPath $packagedQualificationManifestPath) { (Get-FileHash -LiteralPath $packagedQualificationManifestPath -Algorithm SHA256).Hash } else { $null })
    }
    relational_workflow = [ordered]@{
        profile_id = "NTD32-WT2-final-abundance-v1"
        source_mode = "packaged_application_components"
        runner = "iterative_annotation_studio/tools/relational_ntd32_allpairs_train_screen.R"
        external_workflow_source_required = $false
        user_rscript_path_required = $false
        locked_parameters = [ordered]@{
            correlation_prefilter = "none; all feature pairs scored"
            cv = "5-fold stratified pair OOF"
            cv_trees = 800
            final_trees = 1200
            negative_ratio = "1:2"
            random_seed = 2025
            threshold_rule = "maximum OOF balanced accuracy, then MCC, then F1"
            post_model_selection = "endpoint Top-200 union"
        }
        integration_probe = $(if ($BundleRRuntime) { "validation/portable_relational_runtime.json" } else { $null })
        bundled_r = [ordered]@{
            included = [bool]$BundleRRuntime
            rscript = $(if ($BundleRRuntime) { "runtime/R/bin/Rscript.exe" } else { $null })
            r_version = $(if ($null -ne $bundledRInfo) { [string]$bundledRInfo.r_version } else { $null })
            platform = $(if ($null -ne $bundledRInfo) { [string]$bundledRInfo.platform } else { $null })
            packages = $(if ($null -ne $bundledRInfo) { $bundledRInfo.packages } else { $null })
            package_directories = $bundledRPackages
            smoke_test = $(if ($BundleRRuntime) { "passed" } else { "not_run" })
        }
    }
    key_assets = @(
        [ordered]@{ path = "demo/PRPN121_SpeciesPrior_Demo.mnqproj"; bytes = (Get-Item $projectPath).Length; sha256 = (Get-FileHash $projectPath -Algorithm SHA256).Hash },
        [ordered]@{ path = "iterative_annotation_studio/resources/species_prior/species_registry.tsv"; bytes = (Get-Item $registryPath).Length; sha256 = (Get-FileHash $registryPath -Algorithm SHA256).Hash; records = 18037 },
        [ordered]@{ path = "iterative_annotation_studio/resources/species_prior/plant_occurrence_prior.sqlite"; bytes = (Get-Item $priorDbPath).Length; sha256 = (Get-FileHash $priorDbPath -Algorithm SHA256).Hash; plant_keys = 52600; species_structure_pairs = 1101041 },
        [ordered]@{ path = "iterative_annotation_studio/resources/molnet_qualifier.png"; bytes = (Get-Item $brandPngPath).Length; sha256 = (Get-FileHash $brandPngPath -Algorithm SHA256).Hash },
        [ordered]@{ path = "iterative_annotation_studio/resources/molnet_qualifier.ico"; bytes = (Get-Item $brandIcoPath).Length; sha256 = (Get-FileHash $brandIcoPath -Algorithm SHA256).Hash }
    )
    demo_metrics = [ordered]@{
        features = 121
        raw_edges = 978
        displayed_edges = 159
        connected_features = 70
        hidden_isolates = 51
        molecular_families = 4
        largest_family = 50
        top_k = 10
        candidate_features = 5
        candidate_rows = 17
        candidate_structures = 17
        feature_2339_query_peaks = 39
        feature_2339_source_seed_peaks = 36
        spectrum_box_zoom = $true
        target_species = "Oryza sativa"
    }
}
$manifest | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $stage "PACKAGE_MANIFEST.json") -Encoding UTF8
Assert-PackageCacheFree $stage

$checksumLines = foreach ($file in Get-ChildItem -LiteralPath $stage -Recurse -File | Sort-Object FullName) {
    if ($file.Name -eq "SHA256SUMS.txt") {
        continue
    }
    $relative = (Get-RelativePath $stage $file.FullName).Replace('\', '/')
    "{0}  {1}" -f (Get-FileHash -LiteralPath $file.FullName -Algorithm SHA256).Hash, $relative
}
$checksumLines | Set-Content -LiteralPath (Join-Path $stage "SHA256SUMS.txt") -Encoding ASCII

Add-Type -AssemblyName System.IO.Compression.FileSystem
[System.IO.Compression.ZipFile]::CreateFromDirectory(
    $stage,
    $archive,
    [System.IO.Compression.CompressionLevel]::Optimal,
    $true
)
$zipHash = (Get-FileHash -LiteralPath $archive -Algorithm SHA256).Hash
"$zipHash  $packageName.zip" | Set-Content -LiteralPath $archiveHash -Encoding ASCII

$files = Get-ChildItem -LiteralPath $stage -Recurse -File
$totalBytes = ($files | Measure-Object Length -Sum).Sum
[System.IO.Directory]::Move(
    (Convert-ToExtendedPath $stage),
    (Convert-ToExtendedPath $finalStage)
)
[PSCustomObject]@{
    Stage = $finalStage
    Archive = $archive
    ArchiveBytes = (Get-Item $archive).Length
    ArchiveSha256 = $zipHash
    PackageFiles = $files.Count
    UnpackedBytes = $totalBytes
} | ConvertTo-Json -Compress
