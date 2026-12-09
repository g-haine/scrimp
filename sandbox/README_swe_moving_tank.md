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

## Research maintenance and qualification status

The detailed scientific and code audit, preserving the original numerical
fingerprint and a chronological qualification log, is
[`SWE_MOVING_TANK_P1_AUDIT.md`](SWE_MOVING_TANK_P1_AUDIT.md).

| Refactoring substep | Current status |
|---|---|
| P1-A — source documentation and HTML | Native-qualified; exact golden outputs |
| P1-B — budget, serialization, figures | Native-qualified; exact golden outputs |
| P1-C1 — accepted FE snapshots and GetFEM integration | Native-qualified |
| P1-C2 — end-wall FE traces and multipliers | Native-qualified |
| P1-C3 — reconstructed BDF Hamiltonian/power | **Native-qualified** |
| P1-C4 — weak moments for phi=1 and phi=xi | **Native-qualified** |
| P1-D1 — initial states and PETSc/DAE settings | **Native-qualified** |
| P1-D2 — domain, FE, states and port registration | **Native-qualified** |
| P1-D3 — physical macros, interconnection, viscous, constitutive and wall bricks | **New: native qualification pending** |

The last native-qualified source is P1-D2, SHA-256
`e560ac7135ce5aa22e717d9bbfa225ab20d05573da3cb646cf222760f85277ce`.
The supplied `p1d2_qualification.zip` reproduces P1-D1 numerical
outputs exactly (31/34 identical files; only source/path metadata
and solver runtime logs differ).

Current P1-D3 source SHA-256 (**requires new native qualification**):
`d51ca9a09e4abe9196e9169b0c471a923d87afebe5232031cb5f2659520cd041`.

P1-D3 extracts macros and the complete pH/direct/PFEM/wall brick list
into two single-file helpers. All original expressions and insertion
order are preserved. The complete model-construction trace equals P1-D2
in 128 mock scenarios. This does **not** substitute for a native solve.

For the current native qualification, use this **fresh** output folder:

```bash
python -m py_compile sandbox/swe_moving_tank_scrimp.py
python sandbox/swe_moving_tank_scrimp.py --self-test
python sandbox/swe_moving_tank_scrimp.py \
    --compare-pfem --wall-audit --no-gifs --scheme bdf \
    --mesh-size 0.1 --degree-h 2 --degree-u 2 \
    --quadrature-order 9 --nu 0.001 --dt 0.002 --final-time 0.04 \
    --output-dir sandbox/outputs/swe_moving_tank/p1d3_qualification
```

`research/sloshing-tank` is the **only** development branch, with
source Git operations on the Ubuntu host and native execution in Docker.
No SCRIMP library edits, no GitHub Actions required, and no beam tasks.
