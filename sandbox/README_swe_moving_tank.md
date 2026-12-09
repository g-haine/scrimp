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
exports upon replay, all 14 old PNGs rerendered with *pixel-identical*
results, historical HTML byte equality, 3 GIFs produced without native
modules, and three-level temporal/mechanical post-analysis from existing
`time_study_v052.zip`. PNG byte strings depend on the Matplotlib version
(v3.10.8 in the local test versus v3.11.2 in the Docker reference).

**Fresh native GetFEM/PETSc qualification of the three-file version is
PENDING.** In particular, `native_states.npz` is new. Do not equate
offline replay with a new native solve.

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
