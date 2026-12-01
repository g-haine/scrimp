# Sloshing tank — original-variable, one-file SCRIMP v1.3.1 research prototype

The full **PDE + ODE model, initial conditions, PETSc integration, FE
interpolation, native diagnostics, NPZ/CSV, Hamiltonian PNG and animated GIF**
now live in exactly **one Python file**:
[`sandbox/sloshing_tank.py`](sloshing_tank.py).

The source is heavily annotated, with the original mathematical expressions,
GetFEM weak-form choices, and each user-facing option explained. There is
**no `ffmpeg` or MP4 dependency**: `matplotlib.animation.PillowWriter`
writes the GIF directly. Matplotlib and Pillow are already available in
the published SCRIMP v1.3.1 image.

## Model: original variables from SWE_Tank.pdf

Unlike the former conservative workaround `mom=alpha_h*alpha_2`,
the new script uses the original original fluid states

```text
alpha_h = b*h
alpha_2 = rho*(u+v)
P = Mt*v + integral(alpha_h*alpha_2) dx
D = tank position
```

with one global algebraic tank speed `v` and the original Hamiltonian.
The nonlinear momentum-mass brick uses the **SCRIMP v1.3.1** API:

```python
S.Brick(
    "M_alpha_2", "alpha_h*alpha_2*Test_alpha_2", [1],
    dt=True, linear=False, position="flow",
    dt_variables=("alpha_2",),
)
```

This means `alpha_h * d_t(alpha_2)`, **not** the unphysical extra
`alpha_2 * d_t(alpha_h)`. The nonlinear lumped DAE uses the deliberately
selected **`init_step_ts_type="pseudo"`** initializer: the v1.3.1
default linear-only algebraic projection cannot handle this model.

## Reproduce the actual GIF with SCRIMP 1.3.1

Using the checked-out `feature/sloshing-tank-v131` branch, with Docker:

```bash
mkdir -p outputs/sloshing_tank_v131
docker run --rm --user "$(id -u):$(id -g)" \
  -e HOME=/tmp -e XDG_CACHE_HOME=/tmp/.cache -e MPLBACKEND=Agg \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -v "$PWD:/work:rw" -w /work \
  ghcr.io/g-haine/scrimp:1.3.1 \
  python sandbox/sloshing_tank.py \
    --mode both --mesh-size 0.1 \
    --time-step 0.002 --final-time 0.1 \
    --fps 10 --seconds 8 \
    --output-dir outputs/sloshing_tank_v131
```

The same command works inside the configured v1.3.1 devcontainer
without the outer `docker run`.

Results in the output directory:
`sloshing_tank.npz` (portable true GetFEM fields),
`sloshing_tank.balance.csv`, `sloshing_tank.metrics.json`,
`sloshing_tank_hamiltonian.png`, and `sloshing_tank.gif`.

Regenerate an animated GIF **without re-running the PDE**:

```bash
python sandbox/sloshing_tank.py --mode render \
  --data outputs/sloshing_tank_v131/sloshing_tank.npz \
  --output-dir outputs/sloshing_tank_rerendered
```

This render-only command requires just NumPy, Matplotlib and Pillow,
**not** GetFEM, PETSc, SCRIMP or `ffmpeg`.

Offline visual self-test (uses intentionally synthetic arrays only
to test the GIF writer and CSV/NPZ round-trip):

```bash
python sandbox/sloshing_tank.py --self-test
```

## Acceptance and physical limitations

A **real released-image GetFEM/PETSc CN** short simulation, time
0→0.02, dt=0.01, passed: relative to the actual physical model,
mass error 8.88e-16, global scalar constraint 1.78e-12,
exact-force-impulse defect 4.13e-8, energy/work accounting defect
2.03e-6. Actual PNG/GIF/NPZ/CSV artifacts were created and retained.

[Native GitHub Actions evidence and artifacts](https://github.com/g-haine/scrimp/actions/runs/46660648671).

**Research prototype, not yet a qualified closed-wall model**:
the old omitted boundary terms remain omitted. A measured maximum
relative fluid speed at the tank walls is 5.43e-4 even in the short
successful run, so exact impermeability is *not enforced*. The reported
viscous/energy balance is a diagnostic conditional on the intended
closed-wall model; do not infer exact energy preservation, full physical
wall boundary conditions, pointwise positive CG2 height or spatial
convergence. The long-time 15-second visualization needs separate
native qualification.

The previous MP4-only branch `feature/sloshing-tank-mp4` (closed PR
#21) is retained solely as historical source evidence; its two-file
simulation/renderer and `ffmpeg` dependency are no longer part of
this one-file workflow.
