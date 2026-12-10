param(
    [Parameter(Mandatory=$true)][string]$ModelDirectory,
    [double]$RelativeTolerance = 0.001,
    [double]$AbsoluteTolerance = 0.01
)
$ErrorActionPreference = 'Stop'
try {
    foreach ($tolerance in @($RelativeTolerance, $AbsoluteTolerance)) {
        if ([double]::IsNaN($tolerance) -or [double]::IsInfinity($tolerance) -or $tolerance -lt 0) { throw 'Tolerances must be finite and nonnegative.' }
    }
    function Read-Gage([string]$path) {
        if (-not (Test-Path -LiteralPath $path -PathType Leaf)) { throw "Missing comparison file: $path" }
        $rows = New-Object 'System.Collections.Generic.List[object]'
        foreach ($line in [IO.File]::ReadLines($path)) {
            $text = $line.Trim()
            if (-not $text -or $text.StartsWith('"')) { continue }
            $tokens = $text -split '\s+'
            $values = New-Object double[] $tokens.Count
            for ($i=0; $i -lt $tokens.Count; $i++) {
                $value = 0.0
                $token = $tokens[$i].Replace('D','E').Replace('d','e')
                if (-not [double]::TryParse($token, [Globalization.NumberStyles]::Float, [Globalization.CultureInfo]::InvariantCulture, [ref]$value) -or [double]::IsNaN($value) -or [double]::IsInfinity($value)) { throw "Invalid numeric value '$token' in $path" }
                $values[$i] = $value
            }
            $rows.Add($values)
        }
        return ,$rows
    }
    $saved = Read-Gage (Join-Path $ModelDirectory 'test-out\vcatch2.gag1.go')
    $actual = Read-Gage (Join-Path $ModelDirectory 'output\vcatch2.gag1.go')
    if ($saved.Count -ne 365 -or $actual.Count -ne 365) { throw "Expected 365 daily rows; saved=$($saved.Count), new=$($actual.Count)." }
    $comparisons = 0
    for ($r=0; $r -lt $saved.Count; $r++) {
        if ($saved[$r].Count -lt 3 -or $saved[$r].Count -ne $actual[$r].Count) { throw "Column count mismatch at row $($r+1)." }
        if ($saved[$r][0] -ne ($r+1) -or $actual[$r][0] -ne ($r+1)) { throw "Expected consecutive daily times 1 through 365; row $($r+1)." }
        for ($c=1; $c -lt $saved[$r].Count; $c++) {
            $a = $actual[$r][$c]
            $b = $saved[$r][$c]
            $limit = $AbsoluteTolerance + $RelativeTolerance * [Math]::Max([Math]::Abs($a), [Math]::Abs($b))
            if ([Math]::Abs($a-$b) -gt $limit) { throw "Row $($r+1), column $($c+1): new=$a, saved=$b, tolerance=$limit." }
            $comparisons++
        }
    }
    Write-Output "PASSED: $comparisons gage values match test-out\vcatch2.gag1.go (365 days)."
    exit 0
} catch {
    Write-Output ('FAILED: saved-results comparison: ' + $_.Exception.Message)
    exit 1
}
