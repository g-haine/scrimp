> **HISTORICAL PILOT, retained for traceability.** This README documents the
> older one-dimensional `sandbox/sloshing_tank.py` (translation-only) model.
> The **current translating + yawing fluid/tank research driver** is
> [`sandbox/swe_moving_tank_scrimp.py`](swe_moving_tank_scrimp.py), documented in
> [`README_swe_moving_tank.md`](README_swe_moving_tank.md).
> Do not use the older pilot's numerical results or its incomplete wall closure
> to characterize the current PFEM qualification.

# Sloshing tank — independent research branch

All research on the translating sloshing tank takes place **only** on
[`research/sloshing-tank`](https://github.com/g-haine/scrimp/tree/research/sloshing-tank).
This branch is a stand-alone research workspace, **not a feature branch
to merge into `master`**. The current baseline is the officially released **SCRIMP 1.3.2**
(tag `v1.3.2`). The original selective-rate `dt_variables=(...)`
API was introduced in 1.3.1. The research branch name, model file and
output paths are deliberately version-independent.

There is **one research Python file**:
[`sandbox/sloshing_tank.py`](sloshing_tank.py). It contains the coupled
1D GetFEM/PETSc PDE–ODE, physical data, model and energy derivation,
initialization, solver, diagnostics, true FE interpolation, portable
NPZ and CSV, Hamiltonian PNG, and GIF export. It has detailed comments
and a CLI. The GIF uses `matplotlib.animation.PillowWriter`, requiring
**no ffmpeg** or external encoding executable.

## Physical state and equations

The original `SWE_Tank.pdf` notation and state variables are used,
not the conservative-momentum workaround from the historical research:

```text
alpha_h = b*h
alpha_2 = rho*(u + v)
P = Mt*v + integral(alpha_h*alpha_2) dx
D = tank position
v = (P - integral(alpha_h*alpha_2) dx) / Mt
```

The nonlinear mass brick expresses `alpha_h*d_t(alpha_2)` rather
than the derivative of `alpha_h*alpha_2`:

```python
S.Brick(
    "M_alpha_2", "alpha_h*alpha_2*Test_alpha_2", [1],
    dt=True, linear=False, position="flow",
    dt_variables=("alpha_2",),
)
```

SCRIMP 1.3.2 supports the generic `init_step_ts_type="algebraic"`
for this qualified nonlinear, semi-explicit constrained DAE. Its
differential initial data are preserved rather than relaxed. The
existing one-file simulation still defaults explicitly to `pseudo`
for reproducibility of earlier runs; use `--initialization algebraic`
to select the v1.3.2 consistent initializer. The admissibility limits
for other models are documented in the stable release.

## Local-first workflow: one SCRIMP folder, one compiled image

Use the **same local Git checkout**, e.g. `~/Simulations/scrimp`,
for every sandbox experiment. The branch `research/sloshing-tank`
is separate from `master`, but requires no additional Git worktree,
simulation project, cloned repository or VS Code Dev Container.

```bash
cd ~/Simulations/scrimp
git fetch origin --prune
git switch research/sloshing-tank  # Or: git switch --track origin/research/sloshing-tank
```

Git may refuse to switch branches when the requested branch is already
checked out in **another worktree**. Inspect `git worktree list`
first; never force-remove or manually delete a worktree containing
uncommitted source or ignored scientific outputs.

Compile the numerical image locally from this checkout:

```bash
# Explicitly uses YOUR Git working tree; does not pull the SCRIMP GHCR image.
# Build from local SCRIMP 1.3.2 sources, without pulling the SCRIMP GHCR image.
# First build compiles patched GetFEM and PETSc Python bindings.
# Native PETSc/SLEPc/MUMPS packages are installed by micromamba.
# A rebuilt image reuses BuildKit native compilation caches.
bash scripts/build-scrimp-local.sh
```

The stable local image name is `scrimp-mpi:research`, independent
of SCRIMP's version. The rebuilt local image is labeled
`org.opencontainers.image.version=1.3.2`; the runner refuses older
images left under that tag. `SCRIMP_LOCAL_IMAGE` changes the tag if needed.
The build script stages a **small tracked-source-only directory**
outside your repository; this protects large untracked simulation
outputs against accidental Docker context transfer. It never uses the
live repository as `docker build ... .`, never pushes to GHCR, and
never removes images or BuildKit caches.

## VS Code: one research workspace and one local image

Open the root of your **existing** `research/sloshing-tank` checkout
in VS Code and invoke **Dev Containers: Reopen in Container**. The
research-root `.devcontainer/devcontainer.json` chooses the locally
built `scrimp-mpi:research` image (not GHCR). Build it first with the
command above. VS Code mounts the same local repository at `/work`,
with Python from `/opt/conda/envs/scrimp/bin/python`; all `outputs/`
and `sandbox/outputs/` remain on the host. There is no separate project
per simulation and no need to modify the stable `master` checkout.

After updating, run
`python -m unittest -v tests.test_sloshing_v132_environment tests.test_sloshing_runtime_version`
before the short native pilot. Use `--walls closed --initialization
algebraic` for the newly qualified generic initializer.

Run one numerical pilot from your single repository:

```bash
bash scripts/run-scrimp-local.sh sandbox/sloshing_tank.py \
  --mode both --mesh-size 0.25 \
  --time-step 0.01 --final-time 0.02 \
  --save-step 0.01 --fps 8 --seconds 6 \
  --output-dir outputs/sloshing_tank
```

**Other simulations use the identical runner:**

```bash
bash scripts/run-scrimp-local.sh sandbox/other_simulation.py
```

For MPI2 set `SCRIMP_MPI_RANKS=2` on the same invocation; use
`SCRIMP_MPI_OVERSUBSCRIBE=1` for functional oversubscription tests.
`SCRIMP_DOCKER_NO_SUDO=0` is available only if your local Docker
daemon requires `sudo`. All runtime outputs remain on the host.

`outputs/sloshing_tank/` contains the real saved GetFEM fields
(`sloshing_tank.npz`), balance CSV, metrics JSON,
Hamiltonian PNG and `sloshing_tank.gif`. The top-level `outputs/`
directory is already ignored by Git.

To render a new GIF **without repeating the numerical computation**,
you need only NumPy, Matplotlib and Pillow locally:

```bash
python sandbox/sloshing_tank.py --mode render \
  --data outputs/sloshing_tank/sloshing_tank.npz \
  --output-dir outputs/sloshing_tank/rendered
```

The solver-independent GIF/CSV/NPZ round-trip self-test is
`python sandbox/sloshing_tank.py --self-test`.

The GitHub Actions workflow uses a **separate, explicit**
`SCRIMP_IMAGE` variable (currently the accepted published 1.3.1
reference) so its tests are reproducible without depending on your
workstation. Local development defaults instead to the image you
compiled yourself.

### Inspect Docker clutter before deleting anything

```bash
docker image ls --format '{{.Repository}}:{{.Tag}}  {{.ID}}  {{.Size}}' \
  | grep -E '^(scrimp-mpi|ghcr.io/g-haine/scrimp):' || true
docker ps -a --format '{{.Image}}  {{.Names}}  {{.Status}}'
docker system df
docker builder du
```

After `scrimp-mpi:research` has passed the pilot, remove **only**
explicitly selected old SCRIMP tags with `docker image rm TAG`.
Do **not** indiscriminately run `docker system prune -a`,
`docker builder prune -a`, or `docker volume prune`: those
can destroy useful native compilation caches, unrelated images,
volumes or research results.

## Current scientific qualification and limits

A genuine short native run in released SCRIMP 1.3.1 passed, with
`h=0.25`, `dt=0.01`, `T=0.02`, and generated real
NPZ/CSV/PNG/GIF outputs. Observed maximum errors:
fluid mass `8.88e-16`, global scalar constraint `1.78e-12`,
force impulse `4.13e-8`, energy accounting `2.03e-6`.
[Native evidence and real outputs](https://github.com/g-haine/scrimp/actions/runs/46660648671).

**Research warning:** the previous weak formulation omits boundary
terms yet does not enforce the impermeable wall condition `u=0`:
a native short run measured maximum relative wall velocity
`5.43e-4`. Energy accounting is therefore a diagnostic, NOT
proof of physical impermeability, exact energy conservation,
pointwise CG2 positivity, spatial convergence or long-time accuracy.
See [issue #38](https://github.com/g-haine/scrimp/issues/38).

## Preserved research history

The earlier `feature/sloshing-tank-mp4` (closed PR #21) had 16
independent commits. It has been preserved as the **second parent of a
Git merge commit** on this research branch using the current GIF
source tree as the intended resolution. Thus historical work is
available through `git log --all` / `git log research/sloshing-tank`,
without reverting to the old FFmpeg dependency. The former
`feature/sloshing-tank-v131` source history is likewise an ancestor
of this branch. There is no intention to merge these research
changes into `master`.
