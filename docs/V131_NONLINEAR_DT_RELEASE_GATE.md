# SCRIMP v1.3.1 — nonlinear time-dependent mass hotfix release gate

**Status, 1 December 2026: PREPARATION ONLY. No `v1.3.1` tag,
stable Docker image, wheel, or GitHub Release has been published.**
Based on the released `v1.3.0` tag; fix branch
`fix/nonlinear-dt-partial-mass`, draft PR #33, issue #34.

## 1. Why this is a patch release, not a new physics feature

For nonlinear `dt=True` weak bricks, SCRIMP v1.3.0 constructs the
full GetFEM tangent of the weak primitive. Thus the usual shallow-water
`"h * p . Test_p"` computes `dt(h*p)`, including **spurious**
`p*dt(h)`, instead of physically required `h*dt(p)`.

The distinct v1.3.0 state-dependent-mass Jacobian fix (#27) correctly
differentiates the *implemented* residual but cannot repair its meaning.
The generic **opt-in** API in #33 declares explicitly the temporal
unknowns; existing undeclared bricks keep their original interpretation:

```python
S.Brick("M_p", "h * p . Test_p", [1],
        dt=True, linear=False, position="flow",
        dt_variables=("p",))  # h*dt(p), not dt(h*p)
```

With a full GetFEM primitive Q_b(z) and column selector P_b, the new
mass operator is `sum_b DQ_b(z) P_b`. The Newton correction uses the
**FULL** Hessian columns contracted in `P_b*zd` (not a masked Hessian).

**No automatic heuristic can recover the intended differential variables
for arbitrary weak-form expressions.** Existing scripts that require a
partial nonlinear time derivative need the explicit declaration; **an
upgrade to v1.3.1 alone does not silently change their equations**.
This is important to state in the release notes and user migration guide.

## 2. Numerical evidence already acquired (authentic native runs)

| Acceptance evidence | Result | Reproduction / provenance |
|---|---|---|
| Minimal h*dt(p) vs dt(hp), true GetFEM/PETSc, MPI1/MPI2 | PASS; spurious term 0, unselected control 0.0486111; J-FD error <1e-11 | `scripts/run-partial-dt-mass-native.sh`; issue #34 |
| Actual canonical inviscid SWE weak forms, 1,246 DOFs, MPI1/MPI2 | PASS; full residual/J-FD error 1.11e-8/1.07e-8 vs legacy 2.56e-6 | [native CI](https://github.com/g-haine/scrimp/actions/runs/46628732381) |
| Genuine BDF2 physical inviscid SWE (3 steps), MPI1/MPI2 | PASS; mass drift <3e-15, full FE MPI parity 5.09e-16; finite energy change | [native CI](https://github.com/g-haine/scrimp/actions/runs/46630126294) |
| BDF2 temporal refinement, t_f=3e-4, three stepsizes | PASS; apparent full-FE coefficient order 1.94; H defect shrinks ≈4x per dt halving | [native CI](https://github.com/g-haine/scrimp/actions/runs/46630605683) |
| Controlled rotating viscous LHMNC 2027, CN T=12, h=.25, dt=.01 | PASS solver; energy defect **546x smaller** open and **1310x smaller** closed vs the v1.3.0 operator | [A/B scientific report](https://github.com/g-haine/scrimp/issues/34#issuecomment-7310109727) |
| Same model, dt=.005 | PASS solver; energy defect **1093x smaller** open / **2547x smaller** closed | same audit |

The old T=12 max energy defect did not decrease when dt was halved;
the corrected defect decreases by ~2x. There is a **remaining**
~first-order residual in the model's postprocessed CN energy account.
This is *not* proof of an order-1 FE state trajectory or exact discrete
energy conservation. The closed-loop final Lyapunov gain is mostly
mean-level regulation rather than demonstrated mass-independent damping.

### Spatial refinement: COMPLETED bounded native comparison (2026-12-01)

- [x] Actual MPI1 viscous/rotating/controlled LHMNC run,
  identical physical model and driver SHA256, two meshes
  **h=.25 → h=.20**, CG2, geometrical order 2, CN dt=.01,
  T=12, full open/closed controller schedule. All four cases
  accepted 1200 steps, 0 rejections and 0 nonlinear failures.
- [x] Independent comparison of **1201 real GetFEM-integrated
  saved observables** on bitwise identical physical time grids:
  H, L, K, mass, mean height, dissipation, wall work, normal
  feedback, cumulative outflow, energy and mass balances.
- [x] Discrete-disk geometry area difference diagnosed:
  relative **3.364949e-6**, with area-normalized observables
  and height conservation checked independently.
- [x] Max energy residual open **1.1504741e-7 → 1.0797811e-7**;
  closed **1.8120361e-6 → 1.8401061e-6**. Maximum mass
  residual closed **1.5545504e-7 → 1.5618790e-7**.
  Corrected physical energy accounting survives mesh refinement,
  but is **not monotone in all cases**.
- [x] **Scientific sensitivity explicitly retained**:
  at t=.97 the refined kinetic energy is **15.86% lower**
  than the h=.25 value; final closed K differs by **−5.90%**
  and cumulative viscosity by **+6.21%**. Do not claim
  full velocity/dissipation spatial convergence or field L²
  convergence from these two meshes.
- [x] ZIP CRC, original driver source hash, experimental SCRIMP
  import provenance and source commit verified.
- [x] Native evidence documented without overwriting prior
  outputs in `docs/V131_SPATIAL_QUALIFICATION_20261201.md`;
  fine archive SHA256
  `7e21b48e43542b7989b6c80fded32333116b6fa6999426d2750aa7ad2aa55667`.

**Disposition:** the deliberately bounded **two-grid spatial robustness
release gate passes**. Further h=.16 or common-geometry physical FE-L²
work is recommended before making field-level *publication* claims;
it is not a new unconditional blocker for a focused correctness
patch release. This result is MPI1 only; MPI2 has its own existing
native canonical SWE and mixed-brick acceptance.

## 3. Source/CI readiness before integration

- [x] #33 implementation and explicit `dt_variables` validation.
- [x] Six source regressions (including independent mixed-selector toy model) and full native residual/Jacobian gates.
- [x] **Two simultaneous nonlinear mass bricks with different dt projectors**, actual GetFEM/PETSc MPI1/MPI2: corrected p*hdot residual zero; Jacobian FD rel. 2.71e-11/3.10e-11 ([native CI](https://github.com/g-haine/scrimp/actions/runs/46642151673)).
- [x] Canonical SWE short physical MPI parity and temporal refinement.
- [ ] Review partial-mass PETSc COO/CSR distributed assembly,
  graph reuse and workspace reset; no unbounded memory growth.
- [x] Pass bounded two-grid spatial-robustness acceptance above; local field convergence not claimed.
- [ ] Audit existing unrelated red checks against the actual 1.3.0 tag:
  legacy mock/interface source guards and power-source literal checks.
  Repair **tests if obsolete**, or correct behavior if a real regression
  is demonstrated, in a clearly isolated/traceable change.
- [ ] Run source checks, full physical MPI1/MPI2 gates and documentation
  build on the final **merged-source candidate**, not just the PR head.
- [ ] Confirm no changes in `examples/published/` and no regression of
  old nonlinear bricks with `dt_variables=None`.
- [ ] Ensure user-facing README, `CHANGELOG.md`, Sphinx API/migration
  documentation and setup/version metadata all reference 1.3.1 coherently.

## 4. Docker-first patch release preparation

This is a release **checklist, not a publication script**.

1. Qualify and review #33; preserve source scientific evidence in #34.
2. Merge only after all blocking gates pass and explicitly
   **record the merge SHA**. Complete a final independent clean-checkout
   source/simulation gate.
3. Bump `setup.py`, `docs/source/conf.py` and any other active
   package/docs version locations from `1.3.0` to `1.3.1`
   **on the release candidate**. Rebuild docs and Python wheel,
   check the installed wheel metadata and imported source.
4. Build candidate image **from that exact source revision**,
   e.g. `ghcr.io/g-haine/scrimp:1.3.1-rc1`. Record source
   OCI revision label, platform and immutable `sha256:` manifest
   digest; verify GetFEM/PETSc/MUMPS/mpi4py stack.
5. On a *fresh* Ubuntu/amd64 machine or runner, qualify both
   MPI1/MPI2 native selected-mass tests and a short genuine controlled
   SWE solve, then the standalone project template with
   host-persistent outputs and a real MPI startup.
6. Build a **version-matched standalone** project ZIP pinned to
   the final 1.3.1 image (not to a mutable RC), run it on a fresh
   workspace and confirm output files persist on host.
7. Only then create immutable `v1.3.1` annotated Git tag,
   publish a stable `ghcr.io/g-haine/scrimp:1.3.1` image and
   GitHub Release with notes and qualified artifacts.
   Verify published image/tag/digest after the public pull; no
   assertion of cross-platform Windows/macOS support without tests.
8. Update the main README installation example to highlight
   `1.3.1` after publication; keep 1.3.0 as an existing
   immutable version, with this bug disclosed for affected users.
9. Close #34 **only after** the released patch is checked from
   a user-visible published artifact and `Fixes #34` on #33
   has the intended issue linkage.

**Release-blocking:** merge conflict resolution, final integration CI, wheel
version audit, fresh Docker candidate acceptance. No false claim
that v1.3.1 exists before its exact artifacts are published.
