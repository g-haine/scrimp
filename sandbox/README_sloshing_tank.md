# Sloshing tank — independent research branch

All research on the translating sloshing tank takes place **only** on
[`research/sloshing-tank`](https://github.com/g-haine/scrimp/tree/research/sloshing-tank).
This branch is a stand-alone research workspace, **not a feature branch
to merge into `master`**. The first qualified numerical dependencies
are the publicly released SCRIMP **1.3.1**, but the dependency can
change independently of this branch name, source file and output layout.
The necessary SCRIMP API is `dt_variables=(...)` (available since 1.3.1).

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

The nonlinear mass and global algebraic tank velocity require
`init_step_ts_type="pseudo"`: the default linear-only algebraic
initialization is not appropriate for this coupled model.

## Reproduce the current short research simulation

Select the numerical image separately from this branch. The current
accepted dependency is **1.3.1**; update `SCRIMP_IMAGE` (and the same
centralized variable in the research CI workflow) when another SCRIMP
release has been independently qualified:

```bash
cd ~/Simulations/scrimp
git fetch origin --prune
git switch --track origin/research/sloshing-tank
export SCRIMP_IMAGE=ghcr.io/g-haine/scrimp:1.3.1
mkdir -p outputs/sloshing_tank

docker run --rm --user "$(id -u):$(id -g)" \
  -e HOME=/tmp -e XDG_CACHE_HOME=/tmp/.cache -e MPLBACKEND=Agg \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -v "$PWD:/work:rw" -w /work \
  "$SCRIMP_IMAGE" \
  python sandbox/sloshing_tank.py \
    --mode both --mesh-size 0.25 \
    --time-step 0.01 --final-time 0.02 \
    --save-step 0.01 --fps 8 --seconds 6 \
    --output-dir outputs/sloshing_tank
```

Outputs on the host: `sloshing_tank.npz` (real saved GetFEM
fields), `sloshing_tank.balance.csv`, `sloshing_tank.metrics.json`,
`sloshing_tank_hamiltonian.png` and `sloshing_tank.gif`.

Regenerate a new GIF without the PDE solver (requires only NumPy,
Matplotlib and Pillow, not SCRIMP, GetFEM or ffmpeg):

```bash
python sandbox/sloshing_tank.py --mode render \
  --data outputs/sloshing_tank/sloshing_tank.npz \
  --output-dir outputs/sloshing_tank/rendered
```

The solver-independent GIF/CSV/NPZ round-trip self-test is
`python sandbox/sloshing_tank.py --self-test`.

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
