# SCRIMP v1.3.1 — draft release notes (NOT YET RELEASED)

**Status:** proposed patch release. The v1.3.1 tag and Docker image
do not exist at the time these notes were prepared. This draft must
be revised against the final merge/tag digest before publication.

## Important numerical correctness fix

SCRIMP 1.3.0 can incorrectly represent a *partial nonlinear time
derivative* with a nonlinear `dt=True` weak brick. In particular,
the Saint-Venant mass declaration:

```python
S.Brick("M_p", "h * p . Test_p", [1],
        dt=True, linear=False, position="flow")
```

uses the full GetFEM tangent and assembles
`d_t(h*p) = h*d_t(p) + p*d_t(h)`. When the desired physical
equation contains `h*d_t(p)`, the additional term `p*d_t(h)`
changes the equations and can substantially spoil energy balances.

The v1.3.1 patch **adds** an explicit general-purpose option:

```python
S.Brick("M_p", "h * p . Test_p", [1],
        dt=True, linear=False, position="flow",
        dt_variables=("p",))
```

This restricts **only the time-derivative columns** to the named
dynamic states; all state-dependent coefficients still participate
in the Jacobian. The nonlinear-mass Hessian correction uses the
correct time-projected direction and keeps all state-variation columns.

### Migration and compatibility

**Existing unannotated nonlinear `dt=True` bricks keep their
v1.3.0 semantics.** A user must explicitly set `dt_variables`
for weak expressions that represent a *partial* nonlinear time
derivative. SCRIMP does not infer a physically meaningful choice
from the weak-form string. The usual linear/constant-mass bricks
are unchanged. There is **no silent change of every existing
nonlinear PDE** when upgrading to v1.3.1.

The canonical and sandbox experimental shallow-water models that
require `h*dt(p)` have the selector added in the fix branch.
See `docs/NONLINEAR_DT_PARTIAL_MASS.md` for the mathematics,
limits and example, and issue #34 for the native evidence.

## Numerical acceptance evidence available so far

- Minimal actual GetFEM/PETSc nonlinear mass test, MPI1/MPI2:
  unwanted `p*dt(h)` contribution exactly zero; unmodified
  GetFEM negative control nonzero; production Jacobian FD
  error <1e-11.
- Full canonical inviscid Saint-Venant model (1,246 unknowns),
  native MPI1/2: corrected Jacobian FD discrepancies ≈1.1e-8,
  versus ≈2.56e-6 for the legacy Jacobian.
- Genuine physical BDF2 inviscid Saint-Venant TS, MPI1/MPI2:
  accepted steps, full FE rank parity ≈5e-16, mass drift
  ≈1e-15, no claim of exact BDF2 energy conservation.
- Three temporal BDF2 meshes in time: apparent ~1.94 order of
  finite-element coefficient differences at equal final time.
- Viscous, rotating, boundary-controlled Saint-Venant research
  protocol at T=12, h=.25, dt=.01: **max energy-balance defect
  reduced by ≈546× open / ≈1310× closed**, with exactly matched
  physical models except the nonlinear temporal mass selector;
  analogous improvements for dt=.005.
- **Spatial robustness h=.25→.20 completed**, on the genuine
  viscous rotating boundary-controlled LHMNC model, CN dt=.01,
  T=12, open/closed MPI1, with 1,200 accepted steps per case.
  Max energy residual open **1.1505e-7→1.0798e-7** and
  closed **1.8120e-6→1.8401e-6**; the corrected very-small
  accounting defect is retained. The final closed-loop mean
  level changes by only **2.45e-5**.
  **Caveat:** the local/transient kinetics remain spatially
  sensitive (−15.86% at t=.97, final closed K −5.90%);
  this test does *not* prove spatial convergence of velocities,
  viscosity or a numerical convergence order. See
  `docs/V131_SPATIAL_QUALIFICATION_20261201.md` and #34.

These tests support the specific correction, **not** a general
theorem of exact discrete energy conservation, physically pointwise
positive water height, or proven asymptotic stabilisation by
boundary feedback.

## Distribution and known limits

The recommended path remains a **version-matched Docker image**,
independent project template and persistent host outputs. Native
Conda remains an advanced alternative. Preserve the stable 1.3.0
artifacts unchanged; users who need corrected nonlinear
time-mass semantics should upgrade to the future **verified**
v1.3.1 image *after its release* or explicitly use the experimental
branch while it is under test.

Before publication: record and link final tag SHA, Docker OCI digest,
wheel/ZIP checksum, release artifact paths, final docs build and
fresh-run native MPI results. See
`docs/V131_NONLINEAR_DT_RELEASE_GATE.md`.

**Tracking:** [issue #34](https://github.com/g-haine/scrimp/issues/34),
[draft PR #33](https://github.com/g-haine/scrimp/pull/33).
