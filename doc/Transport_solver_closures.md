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

## IMS BiCGSTAB residual restart

IMS now recovers from the reported exact shadow-residual breakdown in the
pure-advection injection-cell case. When the shadow-residual dot product is
exactly zero after the first iteration, it resets the shadow residual to the
current residual and starts a new search direction. The existing iteration
limit and convergence checks remain in effect; convergence is not forced.
The PCGU/IMS transport tolerance behavior described above is unchanged.

The radial regression's maximum concentration difference from XMD decreased
from 0.0142852962 to 5.9604645e-8. Validation also covered TVD, scaling without
reordering, preconditioners, orthogonalization, and unaffected controls.

## IMS scaling and reordering correction

IMS now rebuilds the ILU0/MILU0 connection map after RCM or minimum-degree
permutation, so the numeric factors and working matrix use the same node
numbering. Row and column scale factors follow that numbering and are restored
before unscaling. CG and BiCGSTAB change/residual norms, including the initial
residual norm, are evaluated consistently in original physical units.

The radial ISCL=1/IORD=1 and 2 cases now complete instead of aborting with a
constant-head-cell dry message. The ISCL=2/IORD=1 concentration error against
XMD drops from about 1.039 to about 3.58e-7 in the regression case.

Failed ILU factorizations preserve their failure status and are retried with
bounded diagonal shifts. If acceptable factors cannot be constructed, the
run stops with `IMS preconditioner failed at maximum diagonal shift.` and
`IMS SOLVER FAILURE`, rather than using incomplete factors. Some MILU choices
on a given model can therefore require another preconditioner or settings;
normal termination is not reported for an unusable factorization.
