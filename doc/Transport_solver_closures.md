# Transport solver closure settings

This note updates the BCT, SMS, PCGU, and IMS input descriptions for the
transport-tolerance correction in this release.

For `LINMETH=2` (PCGU) and `LINMETH=5` (IMS), `CICLOSE` from BCT item 1a is
the transport inner solve's change-convergence closure. The flow residual
closure and truncated-Newton residual cutoff do not apply to that solve.
Existing iteration limits and solver breakdown checks still apply.

| Input or setting | Flow solve | Transport solve, PCGU/IMS |
| --- | --- | --- |
| BCT `CICLOSE` | No effect | Concentration-change closure |
| SMS item 1b `HICLOSE` | Inner head-change closure | Replaced temporarily by `CICLOSE` |
| PCGU `RCLOSEPCGU` / IMS `RCLOSE` | Residual closure | Temporarily set to `HUGE` |
| `TRUNCATEDNEWTON` / `TRUNCATEDNEWTONCUTOFF` | Existing flow behavior | Residual cutoff disabled (`Rcutoff=-1`) |
| SMS `STRESSPERIODSETTINGS`: `HICLOSE`, `RCLOSE` | Updates live flow closures | Transport continues to use `CICLOSE` |
| `ITER1` iteration limit | Existing limit | Existing limit remains in effect |

IMS `DVCLOSE` is an internal value, not an additional field in the SMS IMS
option line. It corresponds to `HICLOSE` for flow and `CICLOSE` for transport.
Transport continues to use BiCGSTAB, regardless of the configured flow
accelerator. PCGU stores its closures as default `REAL`, so its transport
change test uses `REAL(CICLOSE)`.

Before calling the inner transport solver, GWT2SOLVE saves the live closures
and residual cutoff. It installs the transport values and restores the saved
values immediately after the call. This preserves current stress-period flow
settings. The IMS temporary swap changes the live solver object and leaves
`ims_settings` intact. Flow convergence behavior is unchanged.

XMD (`LINMETH=1`) is unchanged by this correction. It already receives
`CICLOSE` as `STOL`; its existing transport handling of the flow `Rcutoff`
also remains unchanged.

## Separate IMS issue

This correction does not repair the reported IMS exact BiCGSTAB breakdown
for a pure-advection injection row with no nonzero off-diagonals. IMS can
leave that inner solve unconverged; with `ITVD=0`, the existing outer
concentration check can still accept the step. That issue requires a separate
fix. The tolerance regression uses a dispersed radial case to test IMS
closure behavior independently of that breakdown.
