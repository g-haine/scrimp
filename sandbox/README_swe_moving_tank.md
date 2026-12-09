# Fluid + translating/yawing rigid tank — canonical research driver

The single canonical Python source for the current model is
[`sandbox/swe_moving_tank_scrimp.py`](swe_moving_tank_scrimp.py).
All work is confined to the independent research branch
[`research/sloshing-tank`](https://github.com/g-haine/scrimp/tree/research/sloshing-tank),
not to SCRIMP releases, examples/published, `master`, or the library internals.
**No beam model or numerical beam coupling is in scope.**

## Qualified immutable baseline (8 December 2026)

- Source SHA-256: `a25252fc67e55b3d85c71a8989ca85e363f3677f831e5bd91c1c5b16997fe011`.
- Git blob: `ec108cb07f66c8df0dd6731ad3769135e3e81f7b`.
- Evidence: the user-generated local archive `weak_moments_v055.zip` (not committed; local output data must stay local).
- Two **independent native** SCRIMP/GetFEM/PETSc solves, 20 accepted BDF steps each; no rejected steps or nonlinear solver failures. Direct viscosity: 178 DOFs; explicit PFEM DG1 resistive port: 258 DOFs.
- Max difference in FE coefficients: `alpha_h=2.22e-15`, `alpha_u=4.94e-12`; max discrepancy in resistive dissipation identity: `1.39e-16 W`.
- The new native weak tests use `phi=1` and `phi=xi`: max **post-startup** residuals are below `3e-10 N` and `1.2e-11 N m` respectively, in both formulations.
- Another native six-solve archive, `time_study_v052.zip` (not committed), contains BDF dt = 2, 1, 0.5 ms. The accepted-state energy-ledger defect exhibits ~quadratic reduction; this does **not** prove discrete Hamiltonian conservation or exact field convergence rates.

## Running inside the locally built research Docker at /work

```bash
python -m py_compile sandbox/swe_moving_tank_scrimp.py
python sandbox/swe_moving_tank_scrimp.py --self-test

# Fresh output directory: this driver intentionally avoids overwriting runs.
python sandbox/swe_moving_tank_scrimp.py \\
    --compare-pfem --wall-audit --no-gifs --scheme bdf \\
    --mesh-size 0.1 --degree-h 2 --degree-u 2 \\
    --quadrature-order 9 --nu 0.001 \\
    --dt 0.002 --final-time 0.04 \\
    --output-dir sandbox/outputs/swe_moving_tank/p0_git_baseline
```

The native directory contains separate `direct/` and `pfem/` records,
`report.json`, FE field arrays, CSV/JSON diagnostics, PNG figures, and
`index.html`. The time-study and offline analyses use the **same Python file**:
`--time-study`, `--analyze-time-study`, and `--analyze-mechanical-exchange`.
GIF export remains available unless `--no-gifs` is set.

## Scientific limits

The present 1-D fluid model is a narrow-width/hydrostatic approximation.
Global momentum bookkeeping and two weak longitudinal tests are not a
complete independent wet-shell traction reconstruction. BDF derivatives
used for the saved-state power/weak diagnostics are reconstructed from
accepted FE coefficients: they are **not** the actual PETSc TS internal
startup/stage rates. The proposed aircraft parameter preset is exploratory
and unvalidated. No beam equations, FE spaces, or beam coupling are implemented.

## Relation to the old pilot

[`sandbox/sloshing_tank.py`](sloshing_tank.py) is retained, unchanged, as the
historical translation-only pilot and Git history. Its older README is
[`README_sloshing_tank.md`](README_sloshing_tank.md). Do not combine the
results of these different models or treat them as equivalent solvers.

## P1 audit and regression contract

The detailed source audit, concrete maintenance risks and staged refactoring
criteria are in [`SWE_MOVING_TANK_P1_AUDIT.md`](SWE_MOVING_TANK_P1_AUDIT.md).
The native-qualified baseline remains pinned in Git history; P1-A/P1-B are
separate presentation/reporting refactors and require native requalification.

## P1-A — Presentation cleanup done (9 December 2026)

This branch includes the first behavior-preserving maintenance pass:

- Simplified and corrected the 1-file module documentation.
- Extracted pure HTML rendering from `create_html_overview()`.
- Added an exact-byte golden HTML regression to `--self-test`.
- Replay of both prior direct/PFEM native `fields.npz` datasets through
  `export_report()` gave **byte-identical CSV/JSON/NPZ/PNG/TXT**, and the
  archived comparison report produced **byte-identical HTML**.

The numerical equations, model assembly, solver, CLI flags/defaults, plot
values and file schemas have **not** changed. The new source SHA-256 is
`39fb7af4f9386b203ac13e690c1b09595d2dfca6049396b807a8cce1a49777d1`.
The original source hash in the qualified-baseline section remains the
provenance of `weak_moments_v055.zip`. Native GetFEM/PETSc requalification
of the refactored source is **still pending**.

## P1-B — Reporting cleanup done (9 December 2026)

`export_report()` now delegates to four named helpers for budget computation,
CSV/JSON/NPZ writing, PNG plotting and human-readable text. Its existing
signature, formulas, output bytes, file order, CLI and solver code are unchanged.
Both native saved datasets were replayed with byte-identical outputs; an
optional native weak-effort CSV path and centrifugal equilibrium plot also
matched the previous version byte-for-byte. The updated SHA-256 is:

`e3a73b98fad2d15a9f0f184de041646bf71994dacfd97df877fb46907813a796`

**P1-B has passed offline and archived-data tests, but has NOT yet passed a
fresh native GetFEM/PETSc solve.** Run the short paired native comparison
before proceeding to P1-C. The older SHA-256 values remain pinned to their
respective archived qualification evidence.

## P1-B native-qualified; P1-C initial extraction pending native run (9 December 2026)

The user-supplied `p1b_qualification.zip` reproduces the old
`weak_moments_v055.zip` numerical output **byte-for-byte**:
31 of 34 shared files, including all numerical arrays, metrics,
wall-energy and weak-test diagnostics, figures and HTML, match exactly.
The other files contain changed source SHA, output paths and run times.
Thus P1-A and P1-B have completed native qualification on the serial
20-step direct/PFEM reference.

The branch now contains the first small **P1-C** extraction:
`native_fe_state_snapshot()` copies accepted FE variables/efforts
and `native_current_volume()` explicitly integrates the current GetFEM
state; the physical formulas and output schema have not changed.
Offline and mock-GetFEM differential regressions PASS, but P1-C
still **requires a fresh native GetFEM/PETSc comparison** before any
further restructuring of stateful routines.

Current P1-C source SHA-256:
`042ece6c1217b3c5f36c9826c914a47c8acddebad2cf29538ad5286062740d5b`.

## P1-C native and offline status (9 December 2026)

P1-C1 (**accepted FE snapshot and current-state integral extraction**) has
now passed a fresh native direct/PFEM run. Its `p1c_qualification.zip`
matches P1-B **byte-for-byte in 31 of 34 shared files**; only the two
execution logs and source/path metadata in `report.json` differ.

The next small P1-C2 change extracts the existing two-end GetFEM
one-sided wall traces into `append_native_wall_diagnostics()`, preserving
signs and row dictionary keys. Its offline self-tests and four mock
direct/PFEM × BDF/CN comparisons PASS. The physical and numerical output
equivalence remains a **pending native gate** for this particular commit.

P1-C2 SHA-256: `65be84675567b1845b2d8147bf3e9260cca9bd897951aa3719c7275f2e3bc104`

## P1-C2 native qualified; P1-C3 BDF power extraction pending native run (9 December 2026)

`p1c2_qualification.zip` matches `p1c_qualification.zip`
**byte-for-byte for 31 of 34 common files**; only solver logs and
source/path metadata differ. Thus the wall-diagnostic extraction
has completed the reference native direct/PFEM qualification.

The current branch additionally isolates the saved-state BDF
Hamiltonian/power and chain-rule diagnostics as
`append_native_bdf_power_diagnostics()`. The same FE co-states,
accepted-node derivatives, expressions and output keys are retained.
Offline tests and four differential mock GetFEM runs pass. However,
**P1-C3 still requires a genuine native GetFEM/PETSc run.**

Current P1-C3 source SHA-256:
`9b3f53907ccc0edf73a130cd18da6c5a7af419aa68c88bcde6658433779fd0a8`.

## Next code step (P1)

Audit and simplify the **single** canonical Python source, with no numerical
behavior change. A refactor must pass the offline self-tests and repeat the
native direct/PFEM qualification before new physics or numerical choices are
introduced. P2 concerns the structured fluid/tank spatial discretization;
P3 concerns longer and refined fluid/tank simulations. Beam tasks are excluded.
