# Selective nonlinear time derivatives (post-v1.3.0 experimental branch)

**Status:** native GetFEM/PETSc **minimal and full weak-form MPI1/MPI2 Jacobian regression PASS** (2026-12-01); **genuine time integration / energy and mass review pending**.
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

After this bounded test succeeds, repeat the independently qualified
#27 full original shallow-water Jacobian regression with the new
physics, and add short physical trajectory, mass, power, positivity
and temporal refinement checks. Neither these regressions nor the
long LHMNC 2027 calculations have been run in the current environment.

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
  The live follow-up is the three-step BDF2 genuine physical
  integration with preserved FE trajectories in
  `scripts/run-partial-dt-shallow-physical.sh`.

Traceability: https://github.com/g-haine/scrimp/issues/34 and draft
https://github.com/g-haine/scrimp/pull/33.
