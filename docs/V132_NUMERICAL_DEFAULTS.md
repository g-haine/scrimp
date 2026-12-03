# SCRIMP v1.3.2 — numerical behavior and local qualification (candidate)

**Status: not released.** This note describes the candidate built locally
from the pinned `v1.3.1` master and the audited *generic* SCRIMP core
changes. It excludes the independent sloshing-tank research, its scripts,
its source files, its scientific assertions and its research workflows.

## Initialization

`init_step_ts_type="algebraic"` is the existing default. In v1.3.2 it
also dispatches nonlinear and eligible global/lumped real semi-explicit
DAEs to guarded index-reduced PETSc implementations: dense reference
at MPI=1 / ≤512 unknowns; distributed sparse KKT otherwise. The
qualified linear PETSc projection is preserved. Prescribed differential
initial coefficients must remain exact, and an incompatible DAE raises
an error. There is **no** silent fallback to a pseudo-step. The latter
remains an explicit historical option.

`SCRIMP_DAE_ALGEBRAIC_BACKEND=auto|dense|sparse` is a diagnostic backend
selector, not a new public initializer or a claim that arbitrary
higher-index DAEs are solvable. The distributed sparse KKT can be
singular in algebraic-rate directions; GMRES may require many iterations
on finer meshes. Robust scalable preconditioning is still open.

## Nonlinear selected mass

For each eligible nonlinear `Brick(..., dt=True,
linear=False, dt_variables=(...))`, `SCRIMP_NONLINEAR_MASS_WEAK=auto`
uses the direct weak residual and exact symbolic GetFEM Newton tangent,
without centered finite differences. Eligible forms have a single
weak test factor and a safely differentiated coefficient; FE and
qualified global single-DOF rates are supported.

Unannotated legacy `dt` bricks, unsupported GWFL expressions,
and not-yet-qualified boundary-localized FE rates **fall back** to the
previous mass matrix/centered finite-difference implementation. Use
`SCRIMP_NONLINEAR_MASS_WEAK=0` for an explicit old-path A/B. The
`=1` option requests the exact pathway but remains fail-safe on
unsupported bricks; it is not a guarantee of universal symbolic
availability. Nonlinear algebraic initialization still receives its
original full tangent mass.

## Evidence to collect locally (NOT claims of release qualification)

- Source and unit tests, exact-default guards, immutable published code.
- Native GetFEM/PETSc DAE initialization on two independent canonical
  models; dense MPI1 and sparse MPI2/4.
- Nonlinear FE/global mass residual and Jacobian equality vs the
  v1.3.1 matrix pathway, on multiple MPI ranks.
- Controlled `IFunction`/`IJacobian` A/B benchmark and measured runtime
  memory in representative complete time integrations.
- **Every maintained top-level example** (not the published research
  examples), including the 1D tutorial and Maxwell 3D, with native
  outputs and MPI variants. Preserve all original output directories.
- HTML, LaTeX and PDF docs once the numerical gates are accepted.
- Separate acceptance decisions for #6, #28 and #39. Issue #38 remains
  OPEN and outside this release.

The full suite is run with `bash scripts/run-v132-local-qualification.sh
--all` **inside the existing local Dev Container**. It creates a new
`sandbox/outputs/v132-local-all-*` evidence directory; any failing
configuration is recorded instead of being silently skipped.

GitHub Actions are reserved for the final candidate publication gate.
