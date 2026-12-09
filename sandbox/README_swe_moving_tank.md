# SCRIMP — 1-D fluid + translating/yawing rigid tank

**One research branch:** `research/sloshing-tank`.
**Exactly three active Python files**, in `sandbox/`:

| File | Responsibility |
|---|---|
| [`swe_moving_tank_scrimp.py`](swe_moving_tank_scrimp.py) | Assemble and solve the coupled SWE/tank system; save native accepted PETSc state vectors, sampled fields, numerical diagnostics, CSV and JSON. **Never generate figures/GIFs/HTML during the solve.** |
| [`swe_moving_tank_tests.py`](swe_moving_tank_tests.py) | Analytic/non-regression tests (`--self-test`) and saved-output verification (`--check-output`). No native solver run required. |
| [`swe_moving_tank_media.py`](swe_moving_tank_media.py) | Regenerate images, GIF animations, HTML review reports and post-hoc time/mechanical analysis entirely from stored numerical results. Does not launch GetFEM/PETSc. |

The old `sandbox/sloshing_tank.py` is a **separate historical, translation-only pilot** retained for provenance; it is not part of this active three-file implementation.
No beam model, SCRIMP library modification, release-version change, or additional worktree/project is involved.

## Reproducible workflow

Run Git commands **on the Ubuntu host**, never inside the research Docker.
Inside Docker the repository is mounted at `/work`.

### 1. Solve and save numerical data

```bash
cd /work
python sandbox/swe_moving_tank_scrimp.py \
    --compare-pfem --wall-audit --scheme bdf \
    --mesh-size 0.1 --degree-h 2 --degree-u 2 \
    --quadrature-order 9 --nu 0.001 --dt 0.002 --final-time 0.04 \
    --output-dir sandbox/outputs/swe_moving_tank/three_files_reference
```

A fresh output directory is required. The native direct and explicit-PFEM
systems are solved independently, and numerical parity/physical runtime
gates are still evaluated by the **simulation driver** as before.
The three-file refactor does **not** change the GetFEM bricks,
the SWE/tank equations, the initial conditions or PETSc/DAE options.

Each `direct/` or `pfem/` directory stores:

- `native_states.npz` — `time` and **all accepted native FE state vectors** `z`, not just visualization samples. Recreating a full GetFEM model still requires compatible SCRIMP version, original code/configuration and stored mesh.
- `fields.npz` — saved physical field arrays on an explicitly labeled common plotting grid, plus GetFEM-integrated physical scalars.
- `wall_energy_native.csv` / `wall_energy_summary.json` — native FE wall, weak-momentum and BDF-candidate diagnostics.
- `timeseries.csv`, `metrics.json`, `parameters.json`, `run_configuration.json`, `summary.txt` and SCRIMP's native mesh and logs.

Top-level `report.json` records numerical verdicts and research caveats.
**The solver does not produce PNG/GIF/HTML anymore**; missing images in
a fresh numerical output is *expected*, not a solver error.

### 2. Run tests independently

```bash
python sandbox/swe_moving_tank_tests.py --self-test
python sandbox/swe_moving_tank_tests.py \
    --check-output sandbox/outputs/swe_moving_tank/three_files_reference
```

For a **historical** archived run made before `native_states.npz` existed,
use `--legacy` with `--check-output`. A `--self-test` compatibility
alias remains in the simulation CLI, but the canonical test command is
the dedicated test file.

### 3. Regenerate figures and videos from saved solutions

```bash
python sandbox/swe_moving_tank_media.py \
    --output-dir sandbox/outputs/swe_moving_tank/three_files_reference

# For PNG/HTML only (faster):
python sandbox/swe_moving_tank_media.py \
    --output-dir sandbox/outputs/swe_moving_tank/three_files_reference --no-gifs
```

Re-rendering from existing results produces the original three per-case
figures, the cross-formulation native diagnostics, optional three GIF
animations, `index.html` and `media_manifest.json`. It can overwrite
the **generated presentation files**, but not `fields.npz`,
`native_states.npz`, numeric CSV/JSON or `report.json`.
The simulation retains legacy `--no-gifs`, `--gif-frames` and
`--gif-fps` flags as **no-ops**; use them on the media command instead.

### Saved three-level BDF study

```bash
python sandbox/swe_moving_tank_scrimp.py --time-study --scheme bdf \
    --dt 0.002 --final-time 0.04 \
    --output-dir sandbox/outputs/swe_moving_tank/three_levels

python sandbox/swe_moving_tank_media.py \
    --output-dir sandbox/outputs/swe_moving_tank/three_levels
python sandbox/swe_moving_tank_media.py --analyze-time-study \
    --output-dir sandbox/outputs/swe_moving_tank/three_levels
python sandbox/swe_moving_tank_media.py --analyze-mechanical-exchange \
    --output-dir sandbox/outputs/swe_moving_tank/three_levels
```

These postprocessors read the existing saved native results and do
not invoke the solver.

## Scientific status and non-regression evidence

**Last fully native-qualified single-file baseline (P1-D3):**
source SHA-256 `d51ca9a09e4abe9196e9169b0c471a923d87afebe5232031cb5f2659520cd041`,
from commit `97828c7`. In `p1d3_qualification.zip`, direct and PFEM
each completed 20 accepted BDF steps (0 rejections/solver failures).
Their numerical outputs were byte-identical to P1-D2 (31/34 files),
with differences only in two runtime logs and source/path metadata.

**Current three-file restructuring (separate qualification gate):**

- Simulation SHA-256: `39408db3744aac2ee0891d0cee5892296ada8605ca09a7c72d86e2fa8e54a9d1`.
- Tests SHA-256: `e91ead2a7207fe175aae0f4e4cb510dc7bb43dff9516933700e1cb3153599218`.
- Media SHA-256: `cd26eaafe5512fa4f79579aa8aa111d8cdc9292e8c3099d3dbeb8ae5a6b361cd`.

**Offline checks PASS:** Python compilation for all three files,
the complete original analytical self-test suite, independent saved-output
validation of legacy P1-D3 numerical arrays, byte-identical CSV/JSON/NPZ
exports upon replay, 13/14 old PNGs exactly reproduced from the native Docker archive; the
14th (weak moments) now has a regression-tested CSV startup filter,
historical HTML bytes when reusing the original media selection,
3 GIFs produced without native modules, and three-level temporal/mechanical
post-analysis from existing
`time_study_v052.zip`. PNG byte strings depend on the Matplotlib version
(v3.10.8 in the local test versus v3.11.2 in the Docker reference).

**Fresh native GetFEM/PETSc qualification of the three-file simulation: PASS**
on the fixed 20-step BDF case. The user-supplied `three_files_reference.zip`
contains the direct and explicit PFEM solutions (21 accepted-state nodes).
Their numerical `fields.npz`, `timeseries.csv`, `metrics.json`,
`wall_energy_native.csv` and `wall_energy_summary.json` are
**byte-for-byte identical** to P1-D3 for both formulations.
Each new `native_states.npz` matches the sample times exactly
and stores a finite coefficient matrix of shape (21,178) for direct
and (21,258) for PFEM. `swe_moving_tank_tests.py --check-output`
reports PASS_SAVED_NATIVE_SOLUTIONS.

The archive has 40 actual files versus 34 in P1-D3: 27 common files
match byte-for-byte, 6 are intentionally new (two native state archives,
three GIFs and `media_manifest.json`). Of the 7 modified common
files, solver logs, text summaries, HTML and `report.json` reflect
the new execution/export workflow. The weak-momentum figure
`11_weak_momentum_constant_and_linear.png` uncovered a **plot-only
CSV startup filtering bug**: an empty saved-node BDF residual at t=0
was kept as `None` with its column still present. That filter has
now been corrected in the media script, with a regression fixture.
The corrected plot agrees *byte-for-byte* with the old in-memory
row format when both are rendered with the same local Matplotlib.
**Re-rendering the corrected figure in the user's Docker remains to
be checked**; it does not require rerunning the solver.

`report.json` intentionally records solver-only outputs, so its
`figures` and `gifs` lists remain empty. All subsequent generated
figures/GIFs and their provenance are listed in
`media_manifest.json`, without rewriting the numerical report.

Current source hashes after the plot-only correction:
- Simulation (UNCHANGED):
  `39408db3744aac2ee0891d0cee5892296ada8605ca09a7c72d86e2fa8e54a9d1`.
- Tests:
  `4b74aa7002897e31a00013afa6216c1f5dd6498f3618c5d6c630b8b58f6d9182`.
- Media:
  `e4c0b22f5f58f0e5cef1b34e6834e143cc8f30b0582b860d3573e35446bdae87`.

### Interpretation limits

- The spatial port-Hamiltonian discretization is **provided by SCRIMP**;
  we are not redesigning or re-proving that general numerical machinery.
- BDF is **not structure-preserving**; in the studied cases it performed
  better than CN/theta midpoint. A small residual normalized by the
  full Hamiltonian does not prove a small defect relative to dissipation.
- Accepted-node reconstructed BDF derivatives are not actual internal
  PETSc TS stage or startup rates.
- Two weak tests (`phi=1,xi`) do not establish all-DOF residual
  convergence or a complete wet-wall force. This narrow-width 1-D
  hydrostatic model does not resolve full physical shell stresses.
- The aircraft parameter preset is exploratory/unvalidated.

See [`SWE_MOVING_TANK_P1_AUDIT.md`](SWE_MOVING_TANK_P1_AUDIT.md)
for historical P1 qualification and
[`SWE_MOVING_TANK_P2_STRUCTURE.md`](SWE_MOVING_TANK_P2_STRUCTURE.md)
for a **historical formal note**, not an active mandate for a new
SCRIMP-wide structure audit.

**Immediate scientific goal after native qualification:** produce
a convincing, reproducible fluid+tank simulation and verify only the
physical/numerical diagnostics pertinent to that simulation.
