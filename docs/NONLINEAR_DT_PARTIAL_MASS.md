# Selective nonlinear time derivatives (post-v1.3.0 experimental branch)

**Status:** native GetFEM/PETSc **minimal and full weak-form Jacobian PASS (MPI1/2), true physical BDF2 3-step PASS (MPI1/2), and three-level BDF2 temporal-refinement audit PASS (MPI1)** on 2026-12-01. Viscous rotating controlled SWE/LHMNC physics and energy balance remain **unqualified**.
This feature is on `fix/nonlinear-dt-partial-mass`, based on the
immutable v1.3.0 release. It is not part of the published 1.3.0 image.

## Scientific defect and intended semantics

The established nonlinear `dt=True` weak brick

```python
S.Brick("M_p", "h * p . Test_p", [1],
        dt=True, linear=False, position="flow")
```

is assembled through GetFEM's full weak-form tangent. For the
primitive `Q(h,p)=h p`, this computes

`DQ(h,p)[hdot,pdot] = p hdot + h pdot`.

The intended shallow-water momentum equation instead contains only
`h pdot`. A full Jacobian correction for the *old* residual, introduced
in v1.3.0 (#27), does not remove this extra `p hdot` term.

## Explicit nonbreaking API

```python
S.Brick("M_p", "h * p . Test_p", [1],
        dt=True, linear=False, position="flow",
        dt_variables=("p",))
```

`dt_variables` is supported for nonlinear implicit `dt=True`,
`position="flow"` bricks. It identifies *state unknowns whose time
derivatives actually multiply the weak mass expression*. The default
`None` retains **all** GetFEM primitive derivatives, as v1.3.0 did.
No heuristic is applied to parse the weak expression and choose variables.

This explicit declaration matters for cross equations:
the test variable in `Test_q` need not be the variable differentiated
in time. Selection must not be inferred from that test variable.

For bricks `Q_b(z)` with a selector `P_b` onto named differential FE
variables, the exact semi-discrete mass action is

```text
F_mass(z,zd) = sum_b DQ_b(z) P_b zd
```

and the correct implicit Newton Jacobian action is

```text
J(v) = sigma * sum_b DQ_b(z) P_b v
       + sum_b D²Q_b(z)[v, P_b zd].
```

The implementation assembles each selected brick separately. It
zeroes only its non-selected **mass matrix columns** before adding
it to the global matrix. The Hessian term instead uses the original
**unrestricted** GetFEM tangent, centrally differenced in the direction
`P_b zd`. For smooth `Q_b`, the symmetry of its second derivative
makes this equal to the exact contracted Hessian above, up to FD error.

For `Q=hp`, this yields `F_mass=h pdot` and
`d_z F_mass=[pdot,0]`, **not** `[pdot,hdot]`.
It is crucial NOT to zero the height column of the Hessian correction.

Linear `dt=True` bricks are unchanged, as are all existing
unannotated nonlinear bricks.

## Source and native testing

Host/source-level tests, no native dependencies:

```bash
python tests/test_partial_dt_mass.py
python -m py_compile scrimp/brick.py scrimp/utils/partial_mass.py \
    scrimp/dphs.py sandbox/probe_partial_dt_mass_native.py
```

From this branch's source checkout, using the official v1.3.0 image
only for the *numerical dependencies*. The recommended one-command
runner preserves MPI1/MPI2 logs in a unique, host-owned output directory:

```bash
bash scripts/run-partial-dt-mass-native.sh
```

The equivalent individual commands are:


```bash
docker run --rm --user "$(id -u):$(id -g)" \
  -e HOME=/tmp -e XDG_CACHE_HOME=/tmp/.cache -e PYTHONPATH=/work \
  -v "$PWD:/work:rw" -w /work \
  ghcr.io/g-haine/scrimp:1.3.0 \
  python -u sandbox/probe_partial_dt_mass_native.py

docker run --rm --user "$(id -u):$(id -g)" \
  -e HOME=/tmp -e XDG_CACHE_HOME=/tmp/.cache -e PYTHONPATH=/work \
  -v "$PWD:/work:rw" -w /work \
  ghcr.io/g-haine/scrimp:1.3.0 \
  mpiexec -n 2 python -u sandbox/probe_partial_dt_mass_native.py
```

Both runs must check:
- a nonzero initial p with hdot alone gives **zero** momentum mass residual;
- the RAW full GetFEM tangent gives a nonzero `p hdot`
  (negative control proving the test is discriminating);
- a nonzero pdot gives nonzero selected `h pdot`;
- the *production* `IFunction`/`IJacobian` directional FD agreement,
  including simultaneous variations in `h,p,hdot,pdot`;
- MPI1/MPI2 parity and no deadlocks.

These native gates have now passed for the **inviscid canonical** model:
full nonlinear Jacobian, three-step physical BDF2 MPI1/2, and a
three-resolution BDF2 fixed-final-time temporal audit. This does not
establish the rotating/viscous controlled 2-D model's discrete power
balance. LHMNC 2027 scenarios must still be rerun with the corrected
momentum dt brick, followed by temporal and spatial refinement.

**Do not merge into master, issue a new release, or reuse existing
LHMNC plots as evidence of the corrected equations before native
validation.** In an independent LHMNC project, update its momentum
dt brick with `dt_variables=("p",)` when running against this
experimental SCRIMP branch; the stable Docker image alone does not
contain this new API.


## Actual native evidence (2026-12-01)

- Discriminating minimal GetFEM/PETSc model, 78 DOFs, MPI1/MPI2:
  selected `p*hdot` contribution `0`; unselected GetFEM negative
  control `0.04861111111115021`; `h*pdot` nonzero, magnitude
  `0.17358964201961055`. Production residual/Jacobian central-FD
  discrepancies `9.48497e-12` and `8.56699e-12` for MPI1/2.
  Source commit `f99211338902f83d80198edf0e77613b9b997ff5`;
  user-uploaded audit archive `partial-mass-f992113-20261201T103454Z-49559.zip`.
- Complete corrected canonical inviscid Saint-Venant, 1246 DOFs,
  genuine frozen explicit gyroscopic forcing, independent nonzero
  time derivative, MPI1/MPI2: corrected Jacobian FD maxima
  `1.10986062e-8` and `1.06984619e-8` vs legacy
  `2.55607878e-6` and `2.55607708e-6`. The GitHub-native
  gate `scripts/run-partial-dt-shallow-regression.sh` passed on
  source revision `da7a220210b12ddda27a169f29a53aae770bcd82`:
  https://github.com/g-haine/scrimp/actions/runs/46628732381
- These prove **selected differential-variable semantics and native
  consistency of the assembled residual/Jacobian**, not exact
  conservation, convergence order, or physical long-time behavior.
  The follow-up true BDF2 physical trajectories and three-grid temporal
  audit have also passed, as detailed below.


### True physical-time acceptance, MPI1/MPI2

The complete canonical inviscid model genuinely solves three BDF2 steps
at dt=1e-4 to t_f=3e-4, preserving initial FE data and with no rejected
steps or nonlinear solver failures. Relative mass drift: 2.66e-15
(MPI1), 7.11e-16 (MPI2); relative Hamiltonian decrease: 1.48445e-7.
The full FE trajectory MPI1/MPI2 relative discrepancy is 5.09e-16;
the final FE evolution norm is 320.13 (non-stationary). Zero boundary
power; no exact BDF2 energy conservation claim.
https://github.com/g-haine/scrimp/actions/runs/46630126294

### True BDF2 three-grid temporal audit at fixed physical t_f

`scripts/run-partial-dt-shallow-refinement.sh` actually integrates the
corrected inviscid problem with each BDF2 dt (and full FE archival).

| BDF2 dt | Steps | (H(tf)-H(0))/H(0) | Max relative mass drift |
| ---: | ---: | ---: | ---: |
| 1e-4 | 3 | -1.4844470648e-7 | 2.6646339852e-15 |
| 5e-5 | 6 | -3.8518684116e-8 | 2.3093494539e-15 |
| 2.5e-5 | 12 | -9.6425381077e-9 | 5.8621947675e-15 |

At the common final physical time, relative full FE differences are
5.3135716728e-6 (coarse vs medium) and 1.3867672805e-6
(medium vs fine). Their ratio implies **apparent order 1.93795623**;
BDF2 second order is *consistent with* this observation but not
formally established by it.

The Hamiltonian change decreases by about a factor four per halving
of dt for this inviscid homogeneous-boundary setting. The relative
energy defect normalized to the **actual energy exchange** is still
one for zero boundary input: **do not claim exact power preservation**.
In particular, this does not explain the earlier nearly dt-independent
defect in the *separate* viscous rotating boundary-controlled LHMNC
simulation.

Full native FE data and diagnostics:
https://github.com/g-haine/scrimp/actions/runs/46630605683


## Patch release 1.3.1 preparation and spatial acceptance

The released **1.3.0 image remains immutable**. The native
opt-in mass correction is prepared for a **1.3.1 patch**, not yet tagged
or distributed. The new `dt_variables` must be explicitly supplied
in weak bricks needing partial time derivatives; a version update
alone does not alter historical unannotated nonlinear bricks.

A strict one-step **spatial** refinement protocol of the corrected
rotating/viscous/controlled LHMNC model is ready in the *independent*
research workspace: same CN dt=.01, T=12, identical feedback law and
physics, curved disk and CG2, **h=.25 → h=.20**, open and closed loop.
Compare only authentic GetFEM integral observables at identical
physical times; also compare area-normalized integrals to control for
discrete disk area changes. Different FE spaces must not be compared
by raw coefficient vectors, and two spatial levels cannot certify an
asymptotic convergence order.

**This two-grid spatial protocol is now completed and independently
qualified with bounded scope.** Both open and closed MPI1 simulations
at h=.20 reached T=12 with 1200 accepted steps and no solver
failures. Max absolute corrected energy accounting defect stayed
small: open 1.1505e-7 (h=.25) -> 1.0798e-7 (h=.20); closed
1.8120e-6 -> 1.8401e-6. Final closed mean height moved by
only 2.45e-5, supporting robust level regulation. The transient
kinetic energy at t=.97 changed by -15.86%, and the final
closed kinetic energy by -5.90%; **spatial field/dissipation
convergence has NOT been demonstrated**. The disk area changes
by 3.36e-6 relatively; the audit includes area-normalized
integrals.

The complete native source/run provenance, ZIP SHA256 and all
limitations are recorded in
`docs/V131_SPATIAL_QUALIFICATION_20261201.md`.

Remaining 1.3.1 requirements: resolve the currently conflicting
draft PR relative to master, re-run native and source CI on the
integrated candidate, then qualify a 1.3.1 wheel and fresh Docker
candidate before the stable tag/publication. See
`docs/V131_NONLINEAR_DT_RELEASE_GATE.md`.

See the user-facing source documentation
`docs/source/nonlinear_mass.rst` and the draft patch notes
`docs/V131_RELEASE_NOTES_DRAFT.md`.

Traceability: https://github.com/g-haine/scrimp/issues/34 and draft
https://github.com/g-haine/scrimp/pull/33.
