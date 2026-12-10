# Verify the Windows installation

Extract the complete GSFLOW-USG ZIP to a writable folder and double-click `run_vcatch_tests.bat` in this folder. No Python installation or Fortran compiler is needed. The launcher uses Windows PowerShell 5.1, included with supported Windows versions; it does not install software or change your system PATH.

The launcher runs `bin/gsflow-usg.exe` for all four V-catchment test problems:

- `v_catchment_2/all_recharge`
- `v_catchment_2/all_recharge_uzf`
- `v_catchment_2/mix`
- `v_catchment_2/mix_uzf`

Each model runs from its own folder. New results go into its regular `output` folder. All project paths are relative to the extracted package, so it can be moved to another Windows computer without editing paths. Keep the `bin`, `scripts`, model inputs, and saved `test-out` folders together. Use x86-64 Windows 10/11 or a compatible Windows Server system.

## What PASSED means

This batch file verifies the executable's DLL imports, runs all four models, checks normal termination, and compares all numeric result columns in each model's `output/vcatch2.gag1.go` against the saved `test-out/vcatch2.gag1.go`. It requires 365 consecutive daily results. It does not compare every output file or the separate MODFLOW-only/Sagehen examples.

Floating-point results may differ slightly across compilers. Each compared value must satisfy:

```text
abs(new - saved) <= 0.01 + 0.001 * max(abs(new), abs(saved))
```

If all four tests reproduce the saved results within this tolerance, the word **PASSED** will be displayed at the prompt:

```text
PASSED: all four models reproduced the saved test-out results.
```

A missing file, failed simulation, incomplete result, invalid numeric value, or result outside tolerance produces **FAILED** and a nonzero exit code. Review `output/vcatch_run.log` and `output/vcatch_compare.log` inside the reported model folder. The window stays open for review. The saved `test-out` files are never overwritten by this batch file.

For use from Command Prompt, including scripts that should not pause:

```bat
tests\run_vcatch_tests.bat --no-pause
```

That example starts from the repository root. The batch file also works from another current directory when invoked by its path.
