[CmdletBinding()]
param()

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'

$releaseRoot = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..'))
$manifestPath = Join-Path $releaseRoot 'MANIFEST.csv'
$checksumPath = Join-Path $releaseRoot 'SHA256SUMS.txt'
$excluded = @('MANIFEST.csv', 'SHA256SUMS.txt')

function Get-RelativeReleasePath([string]$Path) {
    [IO.Path]::GetRelativePath($releaseRoot, $Path).Replace('\', '/')
}

function Get-Role([string]$RelativePath) {
    switch -Regex ($RelativePath) {
        '^analysis/R/' { return 'reusable_r_module' }
        '^analysis/[0-9]{2}_.+\.R$' { return 'analysis_driver' }
        '^analysis/config\.R$' { return 'path_sanitized_config' }
        '^analysis/output/' { return 'aggregate_locked_input' }
        '^analysis/specs/' { return 'analysis_specification' }
        '^reference_results/' { return 'aggregate_reference_result' }
        '^provenance/' { return 'provenance_record' }
        '^environment/' { return 'software_environment' }
        '^tools/' { return 'release_verification_tool' }
        default { return 'documentation_or_metadata' }
    }
}

$payloadFiles = Get-ChildItem -LiteralPath $releaseRoot -Recurse -File |
    Where-Object { $excluded -notcontains (Get-RelativeReleasePath $_.FullName) } |
    Sort-Object { Get-RelativeReleasePath $_.FullName }

$manifestRows = foreach ($file in $payloadFiles) {
    $relative = Get-RelativeReleasePath $file.FullName
    [pscustomobject]@{
        path = $relative
        role = Get-Role $relative
        bytes = $file.Length
        sha256 = (Get-FileHash -LiteralPath $file.FullName -Algorithm SHA256).Hash.ToLowerInvariant()
    }
}

$manifestRows | Export-Csv -LiteralPath $manifestPath -NoTypeInformation -Encoding utf8

$checksumFiles = Get-ChildItem -LiteralPath $releaseRoot -Recurse -File |
    Where-Object { (Get-RelativeReleasePath $_.FullName) -ne 'SHA256SUMS.txt' } |
    Sort-Object { Get-RelativeReleasePath $_.FullName }
$checksumLines = foreach ($file in $checksumFiles) {
    $relative = Get-RelativeReleasePath $file.FullName
    $hash = (Get-FileHash -LiteralPath $file.FullName -Algorithm SHA256).Hash.ToLowerInvariant()
    "$hash  $relative"
}
[IO.File]::WriteAllLines(
    $checksumPath,
    [string[]]$checksumLines,
    [Text.UTF8Encoding]::new($false)
)

Write-Output "Manifest entries: $($manifestRows.Count)"
Write-Output "Checksums: $($checksumLines.Count)"

