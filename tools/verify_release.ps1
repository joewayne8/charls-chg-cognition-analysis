[CmdletBinding()]
param()

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'

$releaseRoot = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..'))
$manifestPath = Join-Path $releaseRoot 'MANIFEST.csv'
$checksumPath = Join-Path $releaseRoot 'SHA256SUMS.txt'
$errors = [Collections.Generic.List[string]]::new()

function Get-RelativeReleasePath([string]$Path) {
    [IO.Path]::GetRelativePath($releaseRoot, $Path).Replace('\', '/')
}

function Add-Error([string]$Message) {
    $errors.Add($Message)
}

if (!(Test-Path -LiteralPath $manifestPath) -or !(Test-Path -LiteralPath $checksumPath)) {
    throw 'MANIFEST.csv or SHA256SUMS.txt is absent.'
}

$manifest = @(Import-Csv -LiteralPath $manifestPath)
$requiredColumns = @('path', 'role', 'bytes', 'sha256')
if (!$manifest.Count -or @($requiredColumns | Where-Object { $_ -notin $manifest[0].PSObject.Properties.Name }).Count) {
    Add-Error 'Manifest schema is incomplete.'
}
if (@($manifest.path | Group-Object | Where-Object Count -ne 1).Count) {
    Add-Error 'Manifest contains duplicate paths.'
}

$actualPayload = @(Get-ChildItem -LiteralPath $releaseRoot -Recurse -File |
    ForEach-Object { Get-RelativeReleasePath $_.FullName } |
    Where-Object { $_ -notin @('MANIFEST.csv', 'SHA256SUMS.txt') } |
    Sort-Object)
$declaredPayload = @($manifest.path | Sort-Object)
if (Compare-Object $declaredPayload $actualPayload) {
    Add-Error 'Manifest inventory does not exactly match the release tree.'
}

foreach ($row in $manifest) {
    $path = Join-Path $releaseRoot ($row.path.Replace('/', [IO.Path]::DirectorySeparatorChar))
    if (!(Test-Path -LiteralPath $path -PathType Leaf)) {
        Add-Error "Manifest file absent: $($row.path)"
        continue
    }
    $file = Get-Item -LiteralPath $path
    $hash = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash.ToLowerInvariant()
    if ([string]$file.Length -ne [string]$row.bytes -or $hash -ne $row.sha256.ToLowerInvariant()) {
        Add-Error "Manifest size/hash mismatch: $($row.path)"
    }
}

$checksumMap = @{}
foreach ($line in Get-Content -LiteralPath $checksumPath) {
    if ($line -notmatch '^([0-9a-f]{64})  (.+)$') {
        Add-Error "Malformed checksum line: $line"
        continue
    }
    if ($checksumMap.ContainsKey($Matches[2])) {
        Add-Error "Duplicate checksum path: $($Matches[2])"
    } else {
        $checksumMap[$Matches[2]] = $Matches[1]
    }
}
$checksumTargets = @(Get-ChildItem -LiteralPath $releaseRoot -Recurse -File |
    ForEach-Object { Get-RelativeReleasePath $_.FullName } |
    Where-Object { $_ -ne 'SHA256SUMS.txt' } |
    Sort-Object)
if (Compare-Object @($checksumMap.Keys | Sort-Object) $checksumTargets) {
    Add-Error 'SHA256SUMS inventory does not exactly match the release tree.'
}
foreach ($relative in $checksumTargets) {
    $path = Join-Path $releaseRoot ($relative.Replace('/', [IO.Path]::DirectorySeparatorChar))
    $hash = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash.ToLowerInvariant()
    if (!$checksumMap.ContainsKey($relative) -or $checksumMap[$relative] -ne $hash) {
        Add-Error "Checksum mismatch: $relative"
    }
}

$allFiles = @(Get-ChildItem -LiteralPath $releaseRoot -Recurse -File)
$forbiddenExtensions = @(
    '.dta', '.sav', '.sas7bdat', '.xpt', '.rds', '.rdata', '.parquet',
    '.feather', '.zip', '.rar', '.7z', '.xlsx', '.xls', '.db', '.sqlite'
)
foreach ($file in $allFiles) {
    $relative = Get-RelativeReleasePath $file.FullName
    if ($file.Extension.ToLowerInvariant() -in $forbiddenExtensions) {
        Add-Error "Forbidden data/archive format: $relative"
    }
    if ($relative -match '(^|/)(__pycache__|cache|tmp|dev)(/|$)') {
        Add-Error "Forbidden cache/development directory: $relative"
    }
    if ($file.Name -match '^(\.env|id_rsa|id_ed25519)$' -or $file.Extension -in @('.pem', '.key')) {
        Add-Error "Likely credential file: $relative"
    }
}

$textExtensions = @('.r', '.md', '.ps1', '.csv', '.txt', '.json', '.yml', '.yaml', '.gitignore')
$absolutePathPattern = '(?<![A-Za-z])(?:[A-Za-z]:[\\/]|\\\\Users\\|/Users/|/home/)'
$emailPattern = '(?i)[A-Z0-9._%+-]+@[A-Z0-9.-]+\.[A-Z]{2,}'
$credentialPattern = '(?i)(api[_-]?key|secret|password|access[_-]?token)\s*[:=]\s*["''][^"'']+'
foreach ($file in $allFiles | Where-Object { $_.Extension.ToLowerInvariant() -in $textExtensions -or $_.Name -eq '.gitignore' }) {
    $relative = Get-RelativeReleasePath $file.FullName
    # This verifier necessarily contains the literal detection expressions.
    # Its integrity is covered by the manifest and checksum checks above.
    if ($relative -eq 'tools/verify_release.ps1') { continue }
    $text = [IO.File]::ReadAllText($file.FullName)
    if ($text -match $absolutePathPattern -or $text -match '(?i)wzh-w') {
        Add-Error "Local absolute path or local username detected: $relative"
    }
    if ($text -match $emailPattern) {
        Add-Error "Email address detected: $relative"
    }
    if ($text -match $credentialPattern) {
        Add-Error "Likely embedded credential detected: $relative"
    }
}

$aggregateFiles = @($allFiles | Where-Object {
    $relative = Get-RelativeReleasePath $_.FullName
    $_.Extension.ToLowerInvariant() -in @('.csv', '.md', '.txt') -and
    ($relative.StartsWith('analysis/output/') -or $relative.StartsWith('reference_results/')) -and
    $relative -notmatch '(?i)manifest|checksum'
})
$standaloneTwelveDigitField = '(?m)(^|,)"?[0-9]{12}"?(,|$)'
$forbiddenIdentifierHeaders = @('id', 'personid', 'participantid', 'householdid', 'communityid', 'participant_row')
foreach ($file in $aggregateFiles) {
    $relative = Get-RelativeReleasePath $file.FullName
    $text = [IO.File]::ReadAllText($file.FullName)
    if ($text -match $standaloneTwelveDigitField) {
        Add-Error "Standalone 12-digit field detected in aggregate artifact: $relative"
    }
    if ($file.Extension.ToLowerInvariant() -eq '.csv') {
        $header = @((Import-Csv -LiteralPath $file.FullName | Select-Object -First 1).PSObject.Properties.Name)
        if (@($header | Where-Object { $_.ToLowerInvariant() -in $forbiddenIdentifierHeaders }).Count) {
            Add-Error "Exact identifier-like CSV header detected: $relative"
        }
    }
}

$formal05Bootstrap = @(Import-Csv -LiteralPath (Join-Path $releaseRoot 'reference_results/formal05/05_bootstrap_diagnostics.csv'))
$formal05FalseColumns = @(
    'participant_ids_returned', 'participant_rows_returned',
    'community_labels_returned', 'replicate_estimates_returned',
    'community_draw_positions_returned', 'task_level_results_returned',
    'module_source_path_returned'
)
foreach ($column in $formal05FalseColumns) {
    if (@($formal05Bootstrap | Where-Object { $_.$column -ne 'FALSE' }).Count) {
        Add-Error "Formal05 privacy flag is not FALSE: $column"
    }
}
$formal05Prep = @(Import-Csv -LiteralPath (Join-Path $releaseRoot 'reference_results/formal05/05_prep_specification.csv'))
if (@($formal05Prep | Where-Object { $_.participant_rows_for_persistence -ne 'FALSE' }).Count) {
    Add-Error 'Formal05 participant_rows_for_persistence is not FALSE.'
}

$formal06Privacy = @(Import-Csv -LiteralPath (Join-Path $releaseRoot 'reference_results/formal06/06_formal_privacy_contract.csv'))
$formal06FalseColumns = @(
    'participant_rows_written', 'participant_ids_written',
    'participant_scores_written', 'community_labels_written',
    'mapping_hash_written'
)
$formal06TrueColumns = @(
    'aggregate_outputs_only', 'text_field_twelve_digit_token_scan_passed',
    'numeric_field_identifier_header_scan_passed',
    'numeric_field_role_scan_passed'
)
foreach ($column in $formal06FalseColumns) {
    if ($formal06Privacy.Count -ne 1 -or $formal06Privacy[0].$column -ne 'FALSE') {
        Add-Error "Formal06 privacy flag is not FALSE: $column"
    }
}
foreach ($column in $formal06TrueColumns) {
    if ($formal06Privacy.Count -ne 1 -or $formal06Privacy[0].$column -ne 'TRUE') {
        Add-Error "Formal06 privacy flag is not TRUE: $column"
    }
}

if ($errors.Count) {
    $errors | ForEach-Object { Write-Error $_ }
    throw "Release verification failed with $($errors.Count) finding(s)."
}

Write-Output "PASS: manifest entries=$($manifest.Count)"
Write-Output "PASS: checksums=$($checksumMap.Count)"
Write-Output "PASS: forbidden data/archive and cache files=0"
Write-Output "PASS: local paths, emails, and embedded credentials=0"
Write-Output "PASS: aggregate identifier-field findings=0"
Write-Output "PASS: Formal05 and Formal06 privacy contracts"
