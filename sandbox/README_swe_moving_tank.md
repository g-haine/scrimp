# SCRIMP — 1-D fluid + translating/yawing rigid tank

## Terminology and archive compatibility (9 December 2026)

**PFEM means Partitioned Finite Element Method**, the mixed finite-element
discretization of the port-Hamiltonian system used in **both** variants.
It is **not** the name of a viscosity model. The two forms compared here are:

- `direct`: weak viscous contribution inserted directly into the momentum
  equation.
- `resistive_port`: the *same viscosity* represented by an explicit
  algebraic resistive port `(f_r,e_r)`, currently in a DG1 space.

**Canonical new CLI:** `--viscosity-form direct|resistive_port` and
`--compare-viscosity-forms`. The old
`--viscosity-form pfem` and `--compare-pfem` are accepted as input
aliases only. Newly generated joint outputs use `direct/` and
`resistive_port/`, with machine-readable status
`PASS_VISCOUS_FORMULATION_PARITY_AND_WALL_DIAGNOSTICS`. The
postprocessors and saved-output checker continue to accept previous
`pfem/` directories, `viscosity_form: pfem` and the old
`PASS_PFEM_DIRECT_PARITY_AND_WALL_DIAGNOSTICS` status. Historical
archives, source hashes and filenames are **not rewritten**:
their `pfem` refers exclusively to the old shorthand for
`resistive_port`; this does not imply a different spatial method.

This nomenclature correction changes neither GetFEM weak expressions
nor any DAE, integration or numerical acceptance threshold. The
historical qualification sections below preserve original logs,
artefact names and command spelling for traceability.

**One research branch:** `research/sloshing-tank`.
**Three primary tank research scripts**, in `sandbox/`:

| File | Responsibility |
|---|---|
| [`swe_moving_tank_scrimp.py`](swe_moving_tank_scrimp.py) | Assemble and solve the coupled SWE/tank system; save native accepted PETSc state vectors, sampled fields, numerical diagnostics, CSV and JSON. **Never generate figures/GIFs/HTML during the solve.** |
| [`swe_moving_tank_tests.py`](swe_moving_tank_tests.py) | Analytic/non-regression tests (`--self-test`) and saved-output verification (`--check-output`). No native solver run required. |
| [`swe_moving_tank_media.py`](swe_moving_tank_media.py) | Regenerate images, GIF animations, HTML review reports and post-hoc time/mechanical analysis entirely from stored numerical results. Does not launch GetFEM/PETSc. |

The old `sandbox/sloshing_tank.py` is a **separate historical, translation-only pilot** retained for provenance; it is not part of this active three-file implementation.
No beam model, release-version change, or additional worktree/project is involved.
The **research branch** also contains opt-in SCRIMP `DPHS` BDF2 startup
and DAE initialization changes; these remain outside `master` and releases.

## Reproducible workflow

Run Git commands **on the Ubuntu host**, never inside the research Docker.
Inside Docker the repository is mounted at `/work`.

### 1. Solve and save numerical data

```bash
cd /work
python sandbox/swe_moving_tank_scrimp.py \
    --compare-viscosity-forms --wall-audit --scheme bdf \
    --mesh-size 0.1 --degree-h 2 --degree-u 2 \
    --quadrature-order 9 --nu 0.001 --dt 0.002 --final-time 0.04 \
    --output-dir sandbox/outputs/swe_moving_tank/three_files_reference
```

A fresh output directory is required. The native direct-weak-term and
explicit-resistive-port representations are solved independently within
the same PFEM spatial discretization. Numerical parity and physical runtime
gates are evaluated by the **simulation driver** as before.
The three-file refactor does **not** change the GetFEM bricks,
the SWE/tank equations, the initial conditions or PETSc/DAE options.

Each new `direct/` or `resistive_port/` directory stores (historical:
`pfem/` for the resistive-port variant):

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

## 9 December 2026 — improving the first physical BDF2 interval (research opt-in)

**Key correction to our earlier interpretation**: PETSc 3.26.1
`TSSolve()` starts with `steprestart=true`; its
`TSBDF_Restart()` solves one **internal BDF1 half-step** at
`t_0+dt/2` and then solves **BDF2 to the first accepted endpoint**
`t_0+dt`. It is **not** a single full-size BE step. The research
driver's former `i=1` backward difference
`(z_1-z_0)/dt` is only an *accepted-endpoint chord*, **not**
the actual PETSc startup derivative. Therefore the historical
`0.695029554 W` first-step *candidate power residual* was
not a rigorous measurement of PETSc's BDF startup residual.
The bona fide accepted-node energy ledger nevertheless has
a pronounced initial contribution: `-0.0006948524657588899 J`
at `t=0.002 s`, versus `-0.0010688466553997523 J` at
`t=0.04 s`, in the *qualified* viscous PFEM baseline. The
first interval accounts for ~65% of the final ledger defect
in magnitude, motivating a controlled startup refinement.
This finite-step ledger is **not** an exact PETSc internal-stage
Hamiltonian law.

**One selectable research hypothesis without replacing PETSc's BDF2**:
`--bdf-startup-substeps {1,2,4}` (default 1 unchanged).
For `s=2`, PETSc integrates the original first physical interval
`[0,0.002]` as **two genuine accepted steps at 0.001 s**,
then the same live TS resumes with `dt=0.002 s`.
For `s=4`, four accepted 0.0005-s steps precede the
return to `dt=0.002 s`. It retains PETSc's own BDF multistep
history and its original nonlinear/DAE/KKT/physical acceptance
gates: no fake stages, private PETSc history injection,
post-solve correction or custom ODE solver. An actual
`TS.setPostStep()` callback restores dt once the first
physical interval has reached `t_0+dt`. The library's
experimental `DPHS.set_time_scheme(bdf_startup_substeps=s)`
consumes the option before creating PETSc.Options(), so it
does not pollute global solver options. The driver uses its
existing `DPHS.solution` and `save_native_states`; the
new accepted first-interval states are SAVED with
`dt_save=dt/s` and **never interpolated**.

For scientifically faithful postprocessing, the established
`bdf2_first_derivative()` now uses variable-step BDF2
coefficients
```text
h=t_i-t_{i-1}, g=t_{i-1}-t_{i-2}
d_t z_i ≈ (2h+g)/(h(h+g)) z_i
        - (h+g)/(hg) z_{i-1}
        + h/(g(h+g)) z_{i-2}.
```
For `h≈g` its previous and already-qualified uniform
formula is preserved exactly. The first accepted-state derivative
is explicitly labeled as an **endpoint chord (not PETSc startup)**
rather than misleadingly called a BE step. Source-only regression
checks protect the schedule and quadratic exactness of both
uniform/variable-step derivatives, and existing chart captions
were corrected. The three-level temporal-study driver propagates
the selected startup schedule and validates the expected saved
state count `nsteps+s`.

**New implementation has NOT yet passed native PETSc/GetFEM
tests.** Proposed quick PFEM-only pilot:
```bash
SCRIMP_DAE_ALGEBRAIC_BACKEND=sparse \
SCRIMP_DAE_RANK_REDUCED_REFERENCE=0 \
SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED=1 \
SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps \
SCRIMP_DAE_RANK_EPS_SHIFT=2e-6 \
SCRIMP_DAE_RANK_EPS_TOL=1e-14 \
SCRIMP_DAE_RANK_NULL_POLISH=1 \
SCRIMP_DAE_RANK_ALGEBRAIC_RATE_SOLVER=bordered_mumps \
mpiexec -n 1 python -u sandbox/swe_moving_tank_scrimp.py \
    --viscosity-form pfem --wall-audit --scheme bdf \
    --mesh-size 0.1 --degree-h 2 --degree-u 2 \
    --quadrature-order 9 --nu 0.001 \
    --dt 0.002 --final-time 0.04 \
    --bdf-startup-substeps 2 \
    --output-dir sandbox/outputs/swe_moving_tank/startup_refined_pfem_s2
```
Compare *actual* accepted-node ledger defects at
`t=.002` and `t=.04` with the immutable serial baseline
`issue43_viscous_pfem_direct_final_parity/pfem/`.
Run the existing `sandbox/swe_moving_tank_tests.py
--check-output` only after a native PASS. First inspect
`TANK_BDF_STARTUP` and verify the full 0.002-s step is
restored and the saved time grid is
`0,.001,.002,.004,...,.04` (22 states for `s=2`).
Then qualify the direct/PFEM joint parity, and optionally
repeat with `s=4` if s=2 shows a reduction in ledger and
stable physical constraints. Do **not** assume any improvement
until native evidence has passed.

The independent generic EPS/DAE initializer's eventual integration
into `master` is postponed at the user's request; all current
tank startup research stays on `research/sloshing-tank`,
with `[skip ci]`, no GitHub Actions, and no release changes.

## 9 December 2026 — native BDF2 two-substep startup qualified

**User-supplied native results** for the *unchanged* 258-DOF
viscous PFEM CG2/CG2-DG1 h=0.1 Q9 moving tank with
`nu=0.001`, BDF2 base `dt=0.002`, final time `T=0.04`,
strict EPS+MUMPS algebraic initialization, opt-in
`--bdf-startup-substeps 2`:
```text
PASS_OFFLINE_ROTATING_TANK_ANALYTIC_TESTS
PASS_UNIFIED_OFFLINE_SELF_TESTS (NOT native GetFEM/PETSc)
TANK_BDF_STARTUP substeps=2 refined_dt=0.001
                 restored_dt=0.002 t=0.002
ISSUE43_EPS_POLISH original null defect:
  1.8847123e-10 -> 7.48294351e-18
original DAE ||F_a|| = 2.56904819e-13 (<= 1e-11)
Steps: 21 (0 rejected, 0 Nonlinear solver failures)
UNIFIED STATUS: PASS_NATIVE_SOLVE_WITH_DIAGNOSTICS
PASS_SAVED_NATIVE_SOLUTIONS ... cases=1
```

The actual `bdf_startup_pfem_s2.zip` supplied by the user
was independently opened, not just inferred from the console.
Its `native/native_states.npz` contains 22 native genuine
accepted FE vectors of width 258, all finite, at **exactly**
`t=[0,0.001,0.002,0.004,...,0.04]`.
`native/run_configuration.json` records
`bdf_startup_substeps=2`; `report.json` records
the original high-index DAE initializer PASS.
The reference is the separately qualified MPI1 unrefined
`issue43_viscous_pfem_direct_final_parity/pfem/` with
the **same** physical system/FE settings/time horizon.

| Accepted-node ledger defect | Original BDF2 | Refined startup s=2 |
|---|---:|---:|
| t=0.002 s | -0.694852465759 mJ | -0.231712131405 mJ |
| t=0.040 s | -1.068846655400 mJ | -0.328674098597 mJ |

Improvements: **66.653%** at the first full physical dt;
**69.250%** at final time. Maximum relative ledger defect
falls from `4.77238e-8` to `1.46752e-8`.
The first refined accepted substep `t=0.001` already
has ledger defect `-0.173823719726 mJ`.
The first 0.002-s interval still contributes ~70.5% of
the final defect (by absolute magnitude).

Other independent native PFEM observations:
```text
relative mass drift = 1.054e-15
max wall relative speed in native FE audit = 1.409e-18 m/s
max PFEM dissipation-port power identity discrepancy =
    8.326672684689e-17 W
max post-first-endpoint BDF2 candidate power defect =
    6.741830451979e-09 W
max post-first-endpoint linear-weak-momentum residual =
    9.345746398992e-12 N*m
total integrated viscous dissipation = 0.002376034123557 J
no applied mechanical work
```

**Important scientific boundary**: the first accepted endpoint
`t=0.001` has an apparent `0.347707535 W` defect
if one divides the endpoint difference by its dt.
That is an **endpoint chord only**; PETSc BDF2 uses an
internal BE half-stage during its restart, which this saved
trajectory does not observe. The following actual
variable-step BDF2 candidate residuals are all <=
`6.75e-9 W`. Neither candidate is a direct PETSc TS
internal-stage power certificate. The accepted-node energy
ledger uses trapezoidal power quadrature, not a fully
discrete port-Hamiltonian energy identity.

### Faster next experiment: s=4 with a smooth BDF timestep ramp

To avoid the *immediate* ratio
`dt/(dt/4)=4` (which exceeds the conventional BDF2
step-ratio zero-stability criterion `1+sqrt(2)≈2.414`),
research-only `a50e636` now schedules:
```text
four accepted dt/4=0.0005 steps: t=0.0005,0.001,0.0015,0.002
two accepted dt/2=0.001 steps: t=0.003,0.004
then ordinary dt=0.002 steps:  t=0.006,...,0.04
```
Adjacent step ratio <=2, 24 accepted steps and 25 FE
snapshots, with the original PFEM physics, DAE gates,
dissipation/energy/wall diagnostics and save schema.
`TANK_BDF_STARTUP_RAMP` confirms the intermediate dt;
`TANK_BDF_STARTUP` confirms restoration at `t=0.004`.
The already-qualified `s=2` schedule is unchanged.
Source-only regression guards for s=4 and the time-study
expected output count were updated in `e6159d5` and
`5a83a8b`. This **s=4 option has not yet been natively
executed**.

Next run PFEM-only `--bdf-startup-substeps 4` in a fresh
directory and compare accepted-node ledger defects at
`t=.002`, `t=.004` and `t=.04` with BOTH s=1 and s=2.
If s=4 is better without harming original physical/DAE
gates, run the established `--compare-pfem --wall-audit`
once for the winning schedule. No new solver,
parallel output backend or extra research driver needed.

The user's request explicitly defers final generalized
initializer qualification/master integration. Continue only
`research/sloshing-tank` and commits `[skip ci]`; do
not spend GitHub Actions or touch releases/master.

## 9 December 2026 — native BDF2 four-substep ramp qualified

The user ran the full real viscosity-PFEM moving-tank system
(`h=0.1, CG2/CG2-DG1, quadrature=9, nu=0.001, BDF2 dt=0.002, T=0.04`)
with the *research-only*, opt-in `--bdf-startup-substeps 4`.
**Source compilation, existing offline self-test, original algebraic DAE
certificate, native PETSc BDF2 solve, all original wall/energy diagnostics,
and existing saved native-output checker PASS.**

```text
EPS Jaa=172 nullity=2:
  null defect 1.8847123e-10 -> 7.48294351e-18
  original reduced KKT residual=5.20732129e-14
  true original initial algebraic residual=2.56904819e-13
TANK_BDF_STARTUP_RAMP substeps=4 refined_dt=0.0005
                       intermediate_dt=0.001 t=0.002
TANK_BDF_STARTUP substeps=4 refined_dt=0.0005
                  restored_dt=0.002 t=0.004
Steps: 24 (0 rejected, 0 nonlinear failures)
UNIFIED STATUS: PASS_NATIVE_SOLVE_WITH_DIAGNOSTICS
PASS_SAVED_NATIVE_SOLUTIONS ... cases=1
```

The actual user-uploaded `bdf_startup_pfem_s4.zip` was opened
independently. The 25 full accepted FE vectors are all finite and
`z.shape=(25,258)`. The time grid is precisely
`0,.0005,.001,.0015,.002,.003,.004,.006,...,.04`;
4 quarter-steps + 2 half-steps + 18 full steps. The
`report.json` startup record marks
`restored=True,first_interval_end=.002,restored_at=.004`.
The physical parameterization, FE topology and original DAE
initializer are unchanged from the previously qualified s=1 and
s=2 viscous PFEM runs.

**Recorded accepted-node trapezoidal energy-ledger defect:**

| Time (s) | Standard BDF2 s=1 (mJ) | Refined s=2 (mJ) | Ramped s=4 (mJ) |
|---|---:|---:|---:|
| .002 | -0.694852466 | -0.231712131 | -0.064377941 |
| .004 | -0.925940842 | -0.277783935 | -0.066057818 |
| .040 | -1.068846655 | -0.328674099 | -0.092999468 |

At T=.04, s=4 improves absolute ledger defect **91.299% vs
s=1**, **71.705% vs s=2**, a **factor 11.493** vs baseline.
The maximum relative accepted-state ledger discrepancy improves
from `4.77238e-8` (s=1) and `1.46752e-8` (s=2)
to `4.152e-9` (s=4). The extra accepted PETSc steps
are only 4 relative to baseline (24 vs 20).

The recorded native physical and weak-form diagnostics for s=4:
```text
maximum relative mass drift=9.0333289348e-16
max |u_relative(walls)|=1.73472347598e-18 m/s
max |P_Y_relative|=6.60496823971e-19 W
max resistive PFEM power-identity defect=1.11022302463e-16 W
max post-startup saved-state BDF2 candidate power residual
  =1.03291735048e-8 W
max post-startup weak momentum test phi=xi residual
  =1.13227760501e-11 N m
integrated viscous dissipation=0.002376937001621 J
final total energy=22396.519180909796 J
```

**Important interpretation:** These are comparisons of accepted-state
*trapezoidal* energy-ledger defects for three **different integration
histories**. The first accepted-state endpoint chord is not the true
internal PETSc BDF2 restart-stage derivative. The improved ledger is
strong evidence of reduced observed time-discretization/energy-quadrature
defect, but it does not by itself establish global solution convergence
order, exact discrete port-Hamiltonian energy preservation, or a more
accurate physical solution without independent temporal refinement.
The s=4 and s=2 final FE states are different, as expected from the
different accepted-step histories; this must not be mistaken for
a direct/PFEM mismatch.

**Next scoped research gate:** Run the existing
`sandbox/swe_moving_tank_scrimp.py --compare-pfem --wall-audit`
with `--bdf-startup-substeps 4`, exact same
original `nu=.001, h=.1, CG2/CG2-DG1, Q9, BDF dt=.002, T=.04`,
the already-qualified EPS/MUMPS rank-reduced initializer and
a fresh output root. Validate FE-coefficient parities **at identical
accepted times with identical refined startup schedule** using
the existing `--compare-pfem` and
`swe_moving_tank_tests.py --check-output`; do not
compare s=1 direct with s=4 PFEM as if histories matched.
Only if direct/PFEM joint result passes, consider making s=4
the **tank research** default, retaining opt-in and qualified
baseline values while work proceeds. Do not change SCRIMP
master, releases, GitHub Actions or the still-deferred generic
#43 initializer integration.

## 9 December 2026 — official joint s=4 direct/PFEM parity PASS

The user ran the already-existing `sandbox/swe_moving_tank_scrimp.py
--compare-pfem --wall-audit --scheme bdf --bdf-startup-substeps 4`
in the real moving-tank system with `h=0.1, CG2/CG2-DG1,
Q9, nu=0.001, base dt=0.002, T=0.04`. The rank-reduced
EPS/MUMPS initializer was kept opt-in with shift `2e-6`,
effective tolerance `1e-14`, and the previously validated
null-basis polishing. Both independent physical systems
accepted 24 genuine BDF steps with **0 rejections and 0
nonlinear failures**; both held the exact staggered schedule
`[0,.0005,.001,.0015,.002,.003,.004,.006,...,.04]`
after the two documented restoration callbacks.
```text
UNIFIED STATUS: PASS_PFEM_DIRECT_PARITY_AND_WALL_DIAGNOSTICS
PASS_SAVED_NATIVE_SOLUTIONS ... cases=2
report.json problems=[]
```
The actual uploaded `bdf_startup_s4_direct_pfem.zip` was
independently inspected. Each NPZ is complete and finite:
`direct/native_states.npz z.shape=(25,178)`,
`pfem/native_states.npz z.shape=(25,258)`. The 25 saved
time grids are exactly equal; maximum consecutive step
ratio is 2. Original initial algebraic accuracy remains
`2.699170137925e-13` (direct) and
`2.569048192598e-13` (PFEM) against unchanged
`1e-11` target. Native in-memory cross-form GetFEM
coefficient parity and scalar/energy/wall checks PASS:
- FE alpha_h max absolute difference: `2.6645352591e-15`.
- FE alpha_u max absolute difference: `4.3662851112e-12`.
- Tank translation D: `5.0076587842e-18 m`.
- Tank theta: `8.6736173799e-19 rad`.
- Tank omega: `2.7755575616e-17 rad/s`.
- Total integrated native FE energy max difference:
  `1.4551915228e-11 J`.
- Weak wall-multiplier sum max difference:
  `2.2518487075e-11 N`.
- Integrated total-energy ledger defect at T=.04:
  `-9.299946416494202e-05 J` direct and
  `-9.299946780291866e-05 J` PFEM;
  their difference is about `3.64e-12 J`.

The *actual observed* accepted-state trapezoidal energy
ledger final defect for s=4 is 91.3% below the unrefined
BDF baseline `-1.0688466554e-3 J` and 71.7% below the
2-substep startup `-3.28674098597e-4 J`.
This establishes a clear *measured* startup-schedule
improvement for this physical and temporal configuration,
**not an exact internal-stage Hamiltonian identity**, nor
an independent demonstration of second-order convergence
of the full nonlinear DAE.

**Research decision:** treat `--bdf-startup-substeps 4`
as the **qualified tank research reference** for further
physics (energy-stage instrumentation, physically complete
wall force/torque). Keep CLI default=1 and retain all three
baseline s=1/2/4 archives for exact reproducibility; do not
silently change global SCRIMP BDF behavior. The user
explicitly postponed the generic rank initializer
final qualification and master/release integration: no
GitHub Actions, merges into master or production default
changes are in scope.

## 9 December 2026 — controlled spin-up from a flat free surface

**Research objective:** observe the *dynamically computed* water profile
approach the centrifugal parabola starting from
`omega(0)=0`, `u_relative(x,0)=0`, `h(x,0)=mean_depth`.
Here **zero means zero FREE-SURFACE DEFORMATION**, not zero
water depth. All original weak PFEM, mechanical coupling, viscous
realizations and DAE gates remain in force; the theoretical parabola
is used only for diagnostics, NEVER to prescribe a solution.

The model already contained the expected steady free-surface shape
for constant spin and zero relative velocity:
```text
h_star(xi; omega) = mean_depth
                   + omega²/(2*g)*(xi² - L²/12),
xi in [-L/2,L/2].
```
The difference edge-minus-centre is `omega²*L²/(8*g)`.
For `L=2 m, omega_target=.8 rad/s` it is about **32.6 mm**,
clearly visible in an unexaggerated surface-DEFORMATION plot.

The existing tank simulator now offers an **opt-in physical external
torque**, not a prescribed angular speed:
```text
omega_cmd(t) = omega_target*(1-exp(-t/tau_ramp))
I_ref = J_tank + rho*width*mean_depth*L³/12
M_applied(t) = I_ref/tau_feedback * (omega_cmd(t)-omega_actual(t))
```
It uses the *actual algebraic angular speed* `om` inside the GetFEM
macro, with the exact same formula in accepted-state physical
power `M_applied*omega_actual`. Existing periodic force and torque
amplitudes must be zero for this first spin-up demonstration; the
existing model and its default `--spinup-target-spin None` are
unchanged. The time constants specify a smooth applied torque,
not an imposed rigid-body trajectory. The isolated `--equilibrium`
flag is forbidden in spin-up (it would start at the target parabola).

The THREE existing files retain their unique responsibilities:
- `sandbox/swe_moving_tank_scrimp.py`: assemble the original PFEM
  physical system; save accepted states, actual torque/work, angular
  speed, the sampled-space RMS errors to both the instantaneous
  and target theoretical parabolas, and velocity/wall/energy histories.
- `sandbox/swe_moving_tank_tests.py`: validate *independently from
  files* the start flat and at rest, true time-dependent torque and
  power, native saved states, mass, wall impermeability, positive
  dissipation, energy quadrature, profile-error provenance and
  reported equilibrium indicators. There is **no claim of reaching
  steady equilibrium simply because the simulation exits successfully**:
  it prints `NOT_YET_NEAR_STEADY_PARABOLA` or
  `NEAR_STEADY_PARABOLA` with explicit normalized criteria
  (spin <1% off target, sampled profile RMS <5% of target parabola
  amplitude, velocity scale <1%).
- `sandbox/swe_moving_tank_media.py`: offline/render-only
  `12_spinup_profiles_and_parabola.png`,
  `13_spinup_physical_dashboard.png`,
  `17_spinup_angular_momentum_ledger.png` (canonical
  `Ptheta(t)-Ptheta(0)` versus integrated `Mext-e_theta`),
  `14_spinup_towards_parabola.gif`;
  when comparing both viscous forms,
  `15_spinup_direct_resistive_port_parity.png`.
  It keeps the historical 01–11 figures/animations.
  The new GIF uses **only genuinely accepted PETSc states**, no
  manufactured time interpolation. Plots show `h-mean_depth`
  in millimetres, not the much larger absolute fluid depth.
  Its optional `--compare-startup-reference OLD_DIR` produces
  `16_spinup_bdf2_startup_comparison.png`, overlays the two
  BDF2 energy ledgers and instantaneous-parabola errors on
  their OWN real time grids, and embeds it in the existing HTML.
  It fails closed if initial physics, FE degrees/mesh, BDF dt, or
  final time differ.

### Initial native smoke test (not proof of physical equilibration)

From the Docker `/work` checkout after host `git pull`, first
execute the solver-free tests:
```bash
python -m py_compile sandbox/swe_moving_tank_scrimp.py \
    sandbox/swe_moving_tank_tests.py sandbox/swe_moving_tank_media.py
python sandbox/swe_moving_tank_tests.py --self-test
```

Then run a **fresh output directory**, with the previously qualified
strict issue43 EPS+MUMPS environment settings and `-n 1`.
Begin with a *single* `--viscosity-form resistive_port`
spin-up, `--spinup-target-spin 0.8 --initial-spin 0
--bump-height 0 --spinup-ramp-time 0.5
--spinup-relaxation-time 1.0` and BDF2
`--bdf-startup-substeps 4`, CG2/CG2-DG1 Q9.
Choosing `nu=0.02` for a first visible numerical demonstration
is deliberately *more viscous than the historical nu=.001
qualification*: it encourages eventual relaxation but is
**not** a calibrated fuel/water case. Run a short native smoke
before longer `--final-time` studies; do not conclude that a
short simulation has reached the parabola.

Validate and render with the **TWO existing sidecar scripts**:
```bash
python sandbox/swe_moving_tank_tests.py --check-output OUTPUT_DIR
python sandbox/swe_moving_tank_media.py --output-dir OUTPUT_DIR \
    --gif-frames 64 --gif-fps 12
```
The media command builds existing images and GIFs, the additional
parabola figures/GIF and a linked `index.html`. The online
numerical report `report.json`, full FE `native_states.npz`,
canonical `fields.npz`, mass/energy/port/wall histories remain
immutable under rerendering.

**Next, only if the independent single-form smoke passes:**
repeat with `--compare-viscosity-forms --wall-audit` to qualify
both weak viscous representations in this NEW forced-spinup
configuration. Once a pair of matched old/new BDF2 startup
experiments passes independently, use
`swe_moving_tank_media.py --output-dir NEW_DIR
--compare-startup-reference OLD_DIR`. The BDF2 comparison is
an accepted-node quadrature defect, not an exact solution error.
Do not infer temporal convergence or exact PETSc TS stage
energy preservation from these figures.

All changes on `research/sloshing-tank` with `[skip ci]`.
The generic initializer's final qualification/master integration
remains postponed as requested.

## 9 December 2026 — high-viscosity flat-rest EPS shift diagnostic (not a physics failure)

The user's first native **flat-rest, torque-controlled spinup** was
run with `nu=0.02`, `--viscosity-form resistive_port`,
`--spinup-target-spin 0.8`, `T=2.0`, `dt=0.002`,
`--bdf-startup-substeps 4`, `MPI=1`, CG2/CG2-DG1,
Q9, `mesh_size=0.1`, EPS shift `2e-6` and rank
relative cutoff `1e-10`. **This attempt FAILED CLOSED before
BDF2 began** (inside the optional issue43 experimental
Hermitian EPS spectral zero-space discovery), *not* on
Hamiltonian physics, forcing or dissipation. The actual
uploaded failed `spinup_parabola_s4_20261209_211425.zip`
contains just a failure `report.json`; no
`native_states.npz`/ `fields.npz` or numerical media can
legitimately be reconstructed. Source compile + all existing
offline tests, including synthetic PNG/GIF generation, PASS.

The user's original native log reported for the Hermitian
`H(Jaa)`: four eigenvalues ~`1e-20` (consistent with
`nullity(Jaa)=2`), first observed nonzero eigenvalue
`1.7713916260971157e-6`, and numerical rank threshold
`1.00124157e-7`. The spectral shift `2e-6` is *larger*
than that first nonzero eigenvalue and violates the
existing EPS zero-target completeness gate
`gap > 2*shift`. Furthermore, the current experimental
routine requires `shift > 10 * threshold`: with
the old threshold that inequality **precludes** any shift
strictly below `gap/2` (available window empty).
This is a numerical EPS target-selection problem for a
NEW viscosity parameter, not evidence that the spinup
torque/energy model has failed.

**First narrowly-scoped retry, with STRICTER (not relaxed)
rank cutoff and smaller shift, leaving the generic
initializer's source and ALL original nonlinear/KKT/DAE
accuracy checks unchanged:**
```bash
export SCRIMP_DAE_RANK_RELATIVE_CUTOFF=2e-11
export SCRIMP_DAE_RANK_EPS_SHIFT=4e-7
```
For the observed matrix-norm scale this implies
`rank_threshold≈2.00248314e-8`,
`10*rank_threshold≈2.00248314e-7<4e-7`,
and `2*shift=8e-7<1.77139163e-6`.
The original four zero values remain vastly below the
new *stricter* threshold. This is a **spectrum-derived
candidate only**; the EPS extraction, left/right rank
certificates, MUMPS polishing, original KKT, original
DAE initialization, actual BDF solve and saved-state
physical/media gates must **all** pass natively before
we claim a qualified trajectory. No solver tolerance
has been relaxed. For a cost-efficient first check use
a **fresh output directory**, otherwise keep the exact
same physical configuration but start with
`--final-time 0.04` or `--final-time 0.1` before
the full 2-s run.

Separately, a direct-weak-viscosity spinup with the
previously qualified EPS shift may isolate the new
time-dependent torque from the resistive-port spectral
change; it is NOT interchangeable physical evidence
for the resistive-port configuration. Do not silently
reinterpret or delete the original failed run. The
automatic generic EPS target selection and final
master integration remain deferred as requested.

## 9 Dec 2026 — automatic EPS shift for the flat-rest spin-up

The short `nu=0.02` viscous resistive-port run at
`T=.08 s` has now passed with MANUAL
`SCRIMP_DAE_RANK_EPS_SHIFT=4e-7` and
`SCRIMP_DAE_RANK_RELATIVE_CUTOFF=2e-11`, including
`Jaa=172`, nullity=2, positive gap `1.77139163e-6`,
original algebraic residual `1.21557306e-12`,
44 accepted BDF2 steps, no rejection/nonlinear failure,
independently validated wall/mass/torque/energy histories,
and the existing offline PNG/GIF/HTML sidecar outputs
(`PASS_SAVED_NATIVE_SOLUTIONS`,
`PASS_MEDIA_GENERATED`). This short run is **not**
steady: `omega_actual=.00472855` versus final target
`omega_target=.8 rad/s`; `NOT_YET_NEAR_STEADY_PARABOLA`
is expected.

To avoid reproducing an ad hoc shift after changing
viscosity, rank, FE order, etc., a GENERIC, research-only
EPS shift selector now supports:
```bash
export SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps
export SCRIMP_DAE_RANK_EPS_SHIFT=auto
```
Unlike the legacy manual shift, auto is a bounded,
spectrum-guided search. Its initial trial is
`16 * max(1e-13,relative_cutoff*||Jaa||_F)`; subsequent
trials reduce the shift using the actual first resolved
positive eigenvalue, with at most four shifts. The
`SCRIMP_DAE_RANK_RELATIVE_CUTOFF` value is **never
changed by the algorithm**; no KKT/nullspace/DAE
certificate is weakened to obtain a result. The
selected shift and all trials are in the new
`ISSUE43_EPS_AUTO_SHIFT` log line and
`hermitian_eps_shift_selection` report field.

First run the source-only guard:
```bash
python -m py_compile scrimp/utils/rank_reduced_hermitian_eps.py \
    scrimp/utils/rank_reduced_distributed.py \
    tests/test_rank_reduced_hermitian_eps_auto.py
python tests/test_rank_reduced_hermitian_eps_auto.py
python tests/test_rank_reduced_distributed.py
```
Then reproduce the *same* single-form `T=.08 s` spin-up
in a **fresh output directory**, change only
`SCRIMP_DAE_RANK_EPS_SHIFT=auto`, leave the
previous `SCRIMP_DAE_RANK_RELATIVE_CUTOFF=2e-11`
in place, and validate every native source/physical
gate with `swe_moving_tank_tests.py --check-output`
and `swe_moving_tank_media.py`. Compare the actual
`native_states.npz` time grid and 258-D full FE
coefficients to the manual-shift result saved at
`spinup_smoke_20261209_211811/native/native_states.npz`
(without changing that archive). Only if this passes,
`unset SCRIMP_DAE_RANK_RELATIVE_CUTOFF` and repeat
with default `1e-10` to exercise the *adaptive*
search across a potentially unsuitable first trial.
Inspect original spectral gap and initial unreduced DAE
residual in BOTH runs. The test only establishes
short-time consistent initialization, not long-time
parabola convergence or generic production readiness.

No default SCRIMP behavior, production release, master
branch, or GitHub Actions has been changed. Further
generic EPS qualification remains separate from the
current moving-tank research.

## 9 Dec 2026 — automatic EPS actual retry qualified with default rank cutoff

The new **adaptive** direct-Hermitian EPS shift-selection gate PASSED
on the real flat-rest/torque spin-up physical tank under
`SCRIMP_DAE_RANK_RELATIVE_CUTOFF` **unset** (default `1e-10`).
This native rank-1 MPI pilot was genuinely GetFEM/PETSc/SLEPc,
`nu=0.02`, `--viscosity-form resistive_port`,
BDF2 + `--bdf-startup-substeps 4`, `dt=.002`, `T=.08`,
CG2/CG2-DG1 and quadrature 9.

The original log and machine-readable native report both record:
```text
ISSUE43_EPS_AUTO_SHIFT selected=4.42847907e-07
  threshold=1.00124157e-07
  attempted=[1.6019865090823256e-06, 4.4284790652427877e-07]
  gap=1.77139163e-06
  search_trials=2
  first trial failure=no_complete_resolved_gap
ISSUE43_EPS_POLISH nullity=2 mode=bordered_mumps
  pre_null_max_defect=4.54695037e-12
  post_null_max_defect=7.68794157e-18
ISSUE43_EPS_REDUCED_KKT size=88 residual=7.83319304e-27
Algebraic DAE initial projection true ||F_a||=1.21557306e-12
  accuracy_met=True
Steps: 44 (0 rejected, 0 nonlinear failures)
UNIFIED STATUS: PASS_NATIVE_SOLVE_WITH_DIAGNOSTICS
SPINUP EVIDENCE integrity=PASS_SPINUP_EVIDENCE_INTEGRITY
  equilibrium=NOT_YET_NEAR_STEADY_PARABOLA
PASS_SAVED_NATIVE_SOLUTIONS ... cases=1
```
The shift reduction explicitly uses the observed first nonzero
eigenvalue, not a model-specific fixed value. The original
nullity/rank/KKT/DAE checks remain strict.

All THREE user-provided ZIPs were read independently:
`spinup_smoke_20261209_211811.zip` (manual shift `4e-7`,
relative cutoff `2e-11`);
`spinup_auto_eps_20261209_212512.zip` (auto one-trial, same
strict cutoff); and
`spinup_auto_default_20261209_212840.zip` (auto two-trial,
default cutoff). Each contains 45 accepted
`native_states.npz` vectors of 258 FE coefficients;
the time grids are *exactly* identical, physics and original
simulation-source SHA256 `993697d746ef076d82034b9d87a392ba24f2807588bcca5c8c0f7747c648bd21`
match. Against the manual baseline,
the **maximum absolute coefficient difference is
`2.200930410145574e-17`** for the *default-cutoff auto*
run (and `3.3068166260807885e-17` for the
strict-cutoff auto run). Sampled depth, total energy
and mass arrays are exactly identical; angular-speed
max difference `4.336808689942018e-19 rad/s`.

This completes the scoped **MPI1 physical auto-EPS shift
one-trial AND genuine retry** qualification at default
rank threshold, but not a full matrix/mesh/MPI2/4
generality proof. Generic #43 production integration,
master/release, and GitHub Actions remain **deferred**.

**Next scoped physics step:** use
`SCRIMP_DAE_RANK_EPS_SHIFT=auto`, leave
`SCRIMP_DAE_RANK_RELATIVE_CUTOFF` unset and run
the same physical configuration to `--final-time 2.0`
in a FRESH output directory, preserving initial spin=0,
bump_height=0, controller target=.8, ramp=.5, feedback
time constant=1, viscosity=.02, all mesh/BDF parameters,
and walls. Call existing
`sandbox/swe_moving_tank_tests.py --check-output`
then `sandbox/swe_moving_tank_media.py --output-dir ...`
after a genuine native PASS. Analyse the saved
`spinup_final_omega`, target/actual centrifugal profile,
normalised profile RMS, remaining relative fluid speed,
external torque/work, dissipation and native wall/energy
ledgers. The resulting 2-second run is a first evolution
study, **not** pre-certified steady-state convergence.

## 9 Dec 2026 — wall-pressure plotting correction (media only)

The `T=2.0 s` spin-up's original
`06_wall_terms_not_total_force.png` made the
"Hydrostatic tank force (pressure expression)" curve
appear absent. Direct inspection of the original
`spinup_parabola_2s_20261209_213058.zip`
`native/wall_energy_native.csv` shows it was a
**physical signed cancellation**, not a missing force:

- `p_hydro_L_N`: `11036.25` to `11214.285784456224 N`
  (positive pressure-force magnitude on left wall).
- `p_hydro_R_N`: the same values to within roundoff
  (positive magnitude on right wall, **opposite normal**).
- `F_hydro_on_tank_N = p_hydro_R_N - p_hydro_L_N`:
  maximum absolute value `9.458744898438454e-11 N`.
- `Y_weak_sum_N`: at most `5.835609773185979e-11 N`;
  separate viscous normal actions grow to
  `+/-0.7261309846 N`.

Displaying only the near-zero hydrostatic resultant on
the same axes as the viscous wall actions concealed
the individually very large ~11 kN pressure forces.
A second confusion would be to sum these separate
contributions and call the result a certified *total*
tank-wall load; **that physical reconstruction is
still an OPEN research question**.

The existing `sandbox/swe_moving_tank_media.py`
now renders its historical
`06_wall_terms_not_total_force.png` with
**three panels**: (1) left/right hydrostatic pressure
magnitudes in kN, with a dashed marked right-hand
trace drawn ABOVE the overlapping left trace;
(2) signed hydrostatic resultant, summed wall
multipliers and two separate viscous normal terms in N,
including a numeric `max|p_R-p_L|` annotation;
(3) relative wall powers. The original
`03_wall_contributions_native.gif` also now
displays the pressure magnitudes above the signed
resultants/viscous traces, showing actual saved
accepted states only. The regression self-test
exercises coincident synthetic 11-kN walls and rejects
inconsistent reported net hydrostatic forces.

No GetFEM model, solver/DAE numerical behavior,
BDF2 controller, source archive or scientific
acceptance threshold was changed. Regenerate all
media offline using
`python sandbox/swe_moving_tank_media.py
--output-dir sandbox/outputs/swe_moving_tank/spinup_parabola_2s_20261209_213058`
after updating the research branch; the original
numeric archive remains unchanged.

## 9 Dec 2026 — dissipation-identity plotting readability

The historical `04_resistive_port_power.png` plotted four
independently evaluated, nearly identical native GetFEM
viscous powers as full-length opaque curves on ONE axis:

- `P_diss_gradient_W = int 4*rho*nu*alpha_h*(Grad(e_u))²`;
- `P_diss_port_W = int e_r*f_r`;
- `P_diss_constitutive_W = int 4*rho*nu*alpha_h*f_r²`;
- `P_diss_weak_gradient_W = int e_r*Grad(e_u)`.

Their coincidence is a desirable **resistive-port
constitutive/weak identity**, but the original overplot
made it impossible to see which independent evidence
was available or how close the identities actually were.

The existing `sandbox/swe_moving_tank_media.py`
now generates **two coordinated panels** under the SAME
`04_resistive_port_power.png` path. Upper: absolute
native dissipative power (mW), single full reference
trace plus distinct real-sample coloured markers for
the three independent port/constitutive/weak integrals.
Lower: **signed** differences
`P_port-P_gradient`,
`P_constitutive-P_gradient` and
`P_weak-P_gradient` **in W**, with their maximum
absolute discrepancies annotated. The *original*
GetFEM numbers and times are used, with NO graphical
vertical shifts, altered data, divide-by-zero near
the initial vanishing power or fake separation. The
original one-panel gradient-only display remains
available for a direct-viscosity-only archive.

A source-only self-test in the already-existing
`sandbox/swe_moving_tank_tests.py` exercises
known synthetic signed differences of both signs,
exact identities, nonfinite rejection, and generated
`04_resistive_port_power.png`. No physical simulation,
DAE, source archive, numerical acceptance gate,
GitHub Action, master or release is modified. After
`git pull`, regenerate this figure/HTML **from the
saved output**:
```bash
python sandbox/swe_moving_tank_tests.py --self-test
MPLBACKEND=Agg python sandbox/swe_moving_tank_media.py \
    --output-dir \
    sandbox/outputs/swe_moving_tank/spinup_parabola_2s_20261209_213058 \
    --gif-frames 64 --gif-fps 12
```
The figure is a **native finite-element dissipation
identity**, NOT proof of a discrete BDF2 chain rule or
an exact PETSc internal-stage energy identity.

## 9 Dec 2026 — native 8-s torque spin-up: near-parabolic equilibrium and mesh-scale residual

**New physically computed long run**, not interpolated/prescribed:
`spinup_parabola_8s_20261209_215852.zip` with its corresponding
`.log` (user-provided original numerical evidence).
Configuration: `research/sloshing-tank`,
`sandbox/swe_moving_tank_scrimp.py` source SHA-256
`993697d746ef076d82034b9d87a392ba24f2807588bcca5c8c0f7747c648bd21`,
`--viscosity-form resistive_port --wall-audit --scheme bdf`,
`mesh_size=.1`, CG2/CG2 with DG1 resistive port,
quadrature 9, `nu=.02`, `dt=.002`, `T=8`,
`--bdf-startup-substeps 4`, `initial_spin=0`,
`bump_height=0`, `target_spin=.8`, controller
ramp time `.5`, feedback time `1`. Native MPI1,
`SCRIMP_DAE_RANK_EPS_SHIFT=auto`, default relative rank
cutoff `1e-10`. The rank-auto selector tried
`1.6019865090823256e-6` then selected
`4.4284790652427877e-7` with observed positive
gap `1.771391626e-6`, Jaa nullity 2,
polished null defect `7.69e-18`, reduced KKT residual
`7.83e-27`, original initial algebraic accuracy
`1.22e-12`. **4004 genuinely accepted BDF steps,
0 rejections, 0 nonlinear failures**,
4005 full `native_states.npz` FE states of 258 DOFs.
`PASS_NATIVE_SOLVE_WITH_DIAGNOSTICS`,
`PASS_SPINUP_EVIDENCE_INTEGRITY`,
`NEAR_STEADY_PARABOLA`, and `PASS_MEDIA_GENERATED`
without warnings.

**Observed accepted-state values (independent reanalysis of
`native/fields.npz` and `native/metrics.json`):**

| t [s] | actual omega [rad/s] | RMS to FINAL parabola [mm] | max relative fluid speed [mm/s] |
|---:|---:|---:|---:|
| 0 | 0 | 9.72871 | 0 |
| 2 | 0.596957621 | 4.32250 | 0.969997 |
| 4 | 0.770042309 | 0.715550 | 0.189228 |
| 6 | 0.795777524 | 0.105254 | 0.026233 |
| 8 | 0.799408060 | 0.0302684 | 0.00408710 |

The final command is `0.799999910 rad/s`; final tracking
difference to ultimate `.8` target is **0.0740%**.
The reduced constant-inertia tracking approximation
`omega_ref=.8*(1-exp(-t))²` predicts
`0.799463350 rad/s` at 8 s, close to the actual
coupled PFEM value. The final parabolic
edge-centre elevation difference is
**32.573381 mm computed versus 32.571521 mm**
for the theoretical parabola at the **actual**
angular speed; the ideal target `.8` has 32.619776 mm.
Mass `~3000 kg` is conserved with max relative drift
`1.58e-13`; max relative wall speed
`8.60e-20`; the model is symmetric and tank
translation ends at `2.43e-16 m`.
Native port dissipation identity max absolute defect
`1.95e-18 W`; wall-power constraints ~`1e-19 W`.

**Energy (accepted-node trapezoidal ledger ONLY,
NOT exact PETSc TS stage power):**
`H(0)=22072.5 J`,
`H(8)=22395.057707734537 J`,
`W_ext=322.5606053580753 J`,
`D_visc=0.0028956085883154003 J`,
final `H-H0-W_ext+D_visc=-2.01495e-6 J`.
Peak absolute ledger defect **`0.000190283 J` at
`t=1.1 s`** (not the same as the final defect);
do not compare only final defect to the total Hamiltonian
to infer exact temporal energy balance. BDF candidate
powers rely on accepted-state reconstruction.

**CRUCIAL spatial convergence warning despite numerical
PASS:** The sample-space RMS residual to the parabola
at **actual instantaneous speed** is non-monotone:
`18.590 um` at `t=2`, `24.924 um` at `t=4`,
`26.579 um` at `t=6`, and `26.810 um` at
`t=8`. At the final time the spatial residual
`h_h(x)-h_star(x;omega_h)` has a clearly repeated
**mesh-scale oscillation with period `h_mesh=.1 m`**:
approximately **-54 micrometres at FE cell
boundaries** and **+26 micrometres at element
midpoints**, with max abs error `53.98 um` and
peak-to-peak ~`80 um`. Its near-periodicity is
verified directly in `fields.npz` at xi spaced
`1/60 m`; it cannot be explained solely by residual
angular-speed tracking. It strongly SUGGESTS
spatial finite-element/weak formulation effects,
but **does not establish their scaling, cause, or
convergence**. The smooth theoretical parabola is
exactly representable by CG2, so the mesh-scale
pattern merits explicit independent examination.

The label `NEAR_STEADY_PARABOLA` is a defined,
**heuristic** gate, not a proof of steady-state
or h/dt convergence. It first becomes true
at about **`t=5.35 s`**, once the actual omega
is within 1% of the ultimate target while shape/
relative velocity already satisfy their existing
criteria. At `t=8 s`, the instantaneous RMS
`26.810 um` is **0.276%** of target parabola
RMS amplitude `9.72871 mm`; target-parabola
RMS `30.268 um` is **0.311%**. The remaining
absolute maximum speed `4.087 um/s` is small but
nonzero. No exact stationary solve has been
qualified.

**Next scoped physical gates, BEFORE declaring
full parabola validation:** (1) repeat
`T=8, dt=.002, CG2/Q9, nu=.02` with
`mesh_size=.05` and the same EPS auto selector;
compare final and time-dependent *instantaneous*
RMS plus cell-scale oscillation amplitude to
`h_mesh=.1`; (2) compare `dt=.001` at the
original mesh to isolate BDF error; (3) independently
qualify `direct` versus `resistive_port` viscosity
realizations within the **same PFEM**.
All must preserve native FE states, mass, wall, torque,
dissipation/energy, and initial algebraic certificates.
Do not modify the physical model or hide the residual
in plot smoothing; do not call the finite-time
accepted-node ledger an exact stage conservation law.
`master`, release, and GitHub Actions remain untouched.

## 9 Dec 2026 — h=0.05 spin-up EPS positive-cluster retargeting (native retry pending)

A first native `T=8 s` spatial refinement of the successful
`h=0.1 m` parabola test to `h=0.05 m` was attempted on
`research/sloshing-tank` using exactly the same:
CG2/CG2 with DG1 resistive viscosity, quadrature 9,
`nu=0.02`, `dt=0.002`, four-substep BDF startup,
flat-rest initial state, `omega_target=0.8 rad/s`,
ramp time 0.5 s, feedback time 1 s, native MPI1,
EPS auto shift, and **default rank relative cutoff**.
Recorded failed output:
`spinup_parabola_h005_20261209_220911`. The refined
model had 498 DOFs. It **failed before the first
temporal step**, in the experimental direct Hermitian
EPS initializer, `UNIFIED STATUS: INCOMPLETE_OR_FAILED`.
No physical/parabolic result should be inferred.

The initial auto shift `~1.6017e-6` landed IN
a dense cluster of nonzero Ritz eigenvalues. All
18 requested Ritz values were from
`9.42688359424407e-7` through
`1.9640987745796043e-6`, with numerical rank
threshold `1.0010650124936385e-7`; thus
**none of these eigenpairs sampled the numerical
zero eigenspace** (whose dimension on the new mesh
remains unqualified). The lowest sampled value is
inside the old conservative 10*threshold rank
ambiguity margin, so the former auto code stopped
with `Direct Hermitian EPS rank ambiguous near cutoff`
without retrying any smaller target.

This event is NOT enough evidence to conclude that
the true algebraic rank is ambiguous: an interior
positive shift can only report a *nonzero spectral
window* and miss all zeros. A generic **opt-in auto
shift-only** correction was therefore committed to
`scrimp/utils/rank_reduced_hermitian_eps.py`.
It distinguishes this specific incomplete sampling
when `num_zero=0` from genuine ambiguity with
zero-mode Ritz values in the same window. Auto mode
first exhausts the existing bounded `nev`
sequence, then records
`positive_target_missed_zero_eigenspace` and
retargets using the smallest observed nonzero
magnitude. With the actual observed spectrum, the
next candidate is `9.42688359424407e-7 / 4
= 2.3567208985610175e-7`, still greater
than the existing auto `2*rank_threshold` floor.
If subsequent EPS resolves a zero eigenspace,
**the original ambiguity margin, rank certificates,
left/right PETSc bases, MUMPS-bordered KKT, original
DAE accuracy and wall/physics checks all still apply**.
No rank cutoff, nullity cap, physical variable,
model equation or global DAE default is changed.
Manual `SCRIMP_DAE_RANK_EPS_SHIFT=<float>`
retains its previous fail-closed behavior.

Source-only regression tests were added in the
existing `tests/test_rank_reduced_hermitian_eps_auto.py`
using all 18 observed Ritz values, an ambiguous
mix of actual zero Ritz + gray band (must FAIL),
retry provenance, bounded failure, and manual
behavior. Execute locally:
```bash
python -m py_compile scrimp/utils/rank_reduced_hermitian_eps.py \
    tests/test_rank_reduced_hermitian_eps_auto.py
python tests/test_rank_reduced_hermitian_eps_auto.py
python tests/test_rank_reduced_distributed.py
```
Only after these tests PASS, rerun the SAME
`h=0.05, T=0.08 s` short spin-up in a **fresh output
directory** with `SCRIMP_DAE_RANK_EPS_SHIFT=auto`
and cutoff still unset. Require that EPS actually
reports a certified selected shift (may take more
than two trials), original reduced KKT/DAE
accuracy and independent
`swe_moving_tank_tests.py --check-output` PASS.
If the new spectrum remains ambiguous near the
unchanged threshold, the correct behavior is
FAIL CLOSED, not forced success.

Only after native short-smoke success, repeat
the 8-s mesh refinement with `h=.05`,
compare full FE states, independent mass/energy/
wall audits and sampled spatial residual patterns
to h=.1 and then run temporal refinement. No
new output from the physical refined-mesh solve
has yet been qualified. There is NO need to
recompute or mutate previous h=.1 archives.
No master, release, or GitHub Actions changes.

## 9 Dec 2026 — MPI-safe outputs (source-only, native qualification pending)

The research driver now creates output directories and writes every shared
CSV, JSON, TXT, NPZ and final report **only on MPI rank 0**. All ranks
continue executing the same PETSc solve and GetFEM spatial diagnostics.
Rank-0 filesystem errors are broadcast; no concurrent `mkdir` or
`np.savez` writers. An `mpiexec -n 2/4 --time-study` invocation is
explicitly rejected (time-study launches its own serial subprocesses).

SCRIMP's DPHS.monitor() uses PETSc Scatter.toAll and a full sequential
GlobalVec at every accepted step. Before saving, this driver verifies
`gf_model.nbdof()` and checks SHA-256 digests of the **entire** accepted
trajectory on each MPI rank. Divergence fails closed, not a local dump.
Source-only regression: `python tests/test_swe_moving_tank_mpi_outputs.py`.

**MPI2/MPI4 native qualification is still pending.** After the EPS-auto
source tests, run short h=.05 smoke simulations separately at MPI1/2/4,
each with a distinct directory, inspect EPS/KKT/algebraic certificates,
independent check-output results, and physical-output parity, before
the 8-s refinement. No historical archives, physical laws, release,
master or GitHub Actions are altered by this change.
