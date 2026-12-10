param([Parameter(Mandatory=$true)][string]$Executable)
$ErrorActionPreference = 'Stop'
try {
    $script:pe = [IO.File]::ReadAllBytes((Resolve-Path -LiteralPath $Executable).Path)
    function U16([int]$offset) { [BitConverter]::ToUInt16($script:pe, $offset) }
    function U32([int]$offset) { [BitConverter]::ToUInt32($script:pe, $offset) }
    $header = U32 60
    if ((U32 $header) -ne 17744) { throw 'Not a Windows PE executable.' }
    if ((U16 ($header + 4)) -ne 34404) { throw 'The release must target Windows x86-64.' }
    $optional = $header + 24
    if ((U16 $optional) -ne 523) { throw 'Expected a PE32+ executable.' }
    $script:sections = @()
    $table = $optional + (U16 ($header + 20))
    for ($i=0; $i -lt (U16 ($header + 6)); $i++) {
        $s = $table + 40*$i
        $script:sections += ,@((U32 ($s+12)), [Math]::Max((U32 ($s+8)), (U32 ($s+16))), (U32 ($s+20)))
    }
    function FileOffset([uint32]$rva) {
        foreach ($s in $script:sections) {
            if ($rva -ge $s[0] -and $rva -lt ($s[0]+$s[1])) { return [int]($rva-$s[0]+$s[2]) }
        }
        throw "Unmapped PE address: $rva"
    }
    function DllName([uint32]$rva) {
        $start = FileOffset $rva
        $end = $start
        while ($script:pe[$end] -ne 0) { $end++ }
        [Text.Encoding]::ASCII.GetString($script:pe, $start, $end-$start).ToLowerInvariant()
    }
    $names = @()
    $directories = $optional + 112
    $imports = U32 ($directories+8)
    if ($imports) {
        $entry = FileOffset $imports
        while ((U32 ($entry+12)) -ne 0) {
            $names += DllName (U32 ($entry+12))
            $entry += 20
        }
    }
    $delays = U32 ($directories+13*8)
    if ($delays) {
        $entry = FileOffset $delays
        while ((U32 ($entry+4)) -ne 0) {
            if (((U32 $entry) -band 1) -eq 0) { throw 'Unsupported VA-based delay import; cannot certify this executable.' }
            $names += DllName (U32 ($entry+4))
            $entry += 32
        }
    }
    # Only DLLs supplied by supported Windows versions are permitted.
    # Compiler, Visual C++ redistributable, OpenMP and other third-party DLLs fail.
    $systemDlls = @('kernel32.dll','kernelbase.dll','ntdll.dll','advapi32.dll',
        'user32.dll','gdi32.dll','gdi32full.dll','shell32.dll','shlwapi.dll',
        'ole32.dll','oleaut32.dll','comdlg32.dll','comctl32.dll','ws2_32.dll',
        'mswsock.dll','winmm.dll','version.dll','rpcrt4.dll','bcrypt.dll',
        'crypt32.dll','secur32.dll','iphlpapi.dll','psapi.dll','setupapi.dll',
        'imm32.dll','winspool.drv','dbghelp.dll','imagehlp.dll','msvcrt.dll','ucrtbase.dll',
        'normaliz.dll','dwmapi.dll','netapi32.dll','userenv.dll','powrprof.dll')
    $names = @($names | Sort-Object -Unique)
    if ($names.Count -eq 0) { throw 'No imports found; cannot certify this executable.' }
    $external = @($names | Where-Object { $_ -notin $systemDlls -and $_ -notmatch '^(api-ms-win-|ext-ms-win-).+\.dll$' })
    Write-Output ('Windows DLL imports: ' + ($names -join ', '))
    if ($external.Count) { throw ('Non-Windows runtime DLL dependencies: ' + ($external -join ', ')) }
    Write-Output 'PASSED: x64 executable imports only Windows system libraries (including delay imports).'
    exit 0
} catch {
    Write-Output ('FAILED: executable portability check: ' + $_.Exception.Message)
    exit 1
}
