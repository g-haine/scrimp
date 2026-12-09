#!/usr/bin/env python3
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Issue #43 — native MPI physical DAE/BDF solve without shared report writers.

Run from /work, after setting the same experimental EPS env as the
successful serial physical case:
    mpiexec -n 1|2|4 python -u sandbox/probe_issue43_physical_mpi.py \
      --output-root sandbox/outputs/swe_moving_tank/issue43_eps_mpi2_smoke

The SAME untouched physical model, degree, viscosity and BDF integrator
are used as in the serial accepted run. Only the output folders are
rank-local, to avoid the main research driver's shared CSV/JSON/NPZ
writers racing under MPI. This is a SOLVER/DAE smoke, not a complete
MPI-qualified physical result or saved-field parity comparison.
"""
import argparse
from pathlib import Path

import numpy as np
from mpi4py import MPI

from swe_moving_tank_scrimp import Physics, create_scrimp_system


def require(result, condition, message):
    if not condition:
        raise RuntimeError(f"{message}; result={result}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, required=True)
    args = parser.parse_args()
    comm = MPI.COMM_WORLD
    rank, size = comm.rank, comm.size
    root = args.output_root.resolve()

    # Each invocation uses a fresh root; preserve previous evidence.
    exists = root.exists() if rank == 0 else None
    exists = comm.bcast(exists, root=0)
    if exists:
        raise RuntimeError(f"Output directory exists; choose a fresh path: {root}")
    if rank == 0:
        root.mkdir(parents=True, exist_ok=False)
    comm.Barrier()
    output = root / f"rank_{rank:03d}"
    output.mkdir(exist_ok=False)

    cfg = Physics(nu=0.0)
    model = create_scrimp_system(
        cfg, mesh_size=0.025, final_time=0.002, dt=0.0005,
        equilibrium=False, output=output, scheme="bdf",
        algebraic_init=True, degree_h=2, degree_u=2,
        quadrature_order=9, viscosity_form="direct")
    model.solve()

    init = getattr(model, "initialization_report", None)
    require(init, isinstance(init, dict) and init.get("status") == "PASS",
            "Native algebraic DAE initializer failed")
    require(init, init.get("differential_initial_exact") is True,
            "Initial differential fields changed")
    reduced = init.get("rank_reduced_distributed", {})
    require(init, reduced.get("spectral_engine") == "eps",
            "Wrong spectral engine")
    require(init, reduced.get("algebraic_rate_solver") == "bordered_mumps",
            "Wrong algebraic reconstruction engine")
    require(init, reduced.get("nullity_jaa") == 2,
            "Physical hidden-constraint dimension differs from serial oracle")
    require(init, reduced.get("reduced_size") == 328,
            "Physical reduced KKT dimension differs from serial oracle")
    require(init, int(getattr(model, "last_ts_converged_reason", 0)) > 0,
            "Native PETSc BDF TS did not converge")

    # The original DAE gates are enforced in the initializer itself.
    # Preserve their values rather than trusting a converged KSP alone.
    full = float(init["native_full_initial_residual_l2"])
    tangent = float(init["differentiated_constraint_residual_l2"])
    algebraic = float(init["native_final_algebraic_residual_l2"])
    if not all(np.isfinite(v) for v in (full, tangent, algebraic)):
        raise RuntimeError("Nonfinite original DAE certification")
    # These are further reporting bounds, not replacements for the
    # original stricter state-dependent initializer thresholds.
    if full > 1e-8 or tangent > 1e-8 or algebraic > 1e-8:
        raise RuntimeError(
            f"Original physical DAE residual too large: "
            f"full={full:.9g}, tangency={tangent:.9g}, "
            f"algebraic={algebraic:.9g}")
    t = np.asarray(model.solution["t"], dtype=float).reshape(-1)
    if (t.size < 2 or not np.all(np.isfinite(t))
            or not np.all(np.diff(t) > 0.)
            or not np.isclose(t[-1], 0.002, rtol=0., atol=1e-10)):
        raise RuntimeError(f"PETSc accepted time history invalid on rank {rank}: {t}")

    local = dict(rank=rank, status=init.get("status"),
                 init_full=full, init_tangency=tangent,
                 init_algebraic=algebraic, times=t.tolist(),
                 last_ts_reason=int(getattr(model, "last_ts_converged_reason", 0)))
    evidence = comm.gather(local, root=0)
    if rank == 0:
        expected = np.asarray(evidence[0]["times"])
        for entry in evidence[1:]:
            if not np.allclose(entry["times"], expected, atol=1e-12, rtol=0.):
                raise RuntimeError(
                    "MPI ranks do not agree on the accepted BDF time grid")
        print(
            f"PASS_ISSUE43_PHYSICAL_MPI_SOLVER mpi={size} "
            f"dofs=658 algebraic=332 nullity=2 reduced=328 "
            f"states={expected.size} final_time={expected[-1]:.9g} "
            f"max_initial_full={max(x['init_full'] for x in evidence):.9g} "
            f"max_initial_tangency={max(x['init_tangency'] for x in evidence):.9g} "
            f"max_initial_alg={max(x['init_algebraic'] for x in evidence):.9g}",
            flush=True)
        print("NOT_YET_QUALIFIED physical MPI energy/field/wall diagnostics",
              flush=True)


if __name__ == "__main__":
    main()
