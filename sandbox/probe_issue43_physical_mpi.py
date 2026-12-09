#!/usr/bin/env python3
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Issue #43 — native MPI physical DAE/BDF solve without shared report writers.

Run from /work, after setting the same experimental EPS env as the
successful serial physical case:
    mpiexec -n 1|2|4 python -u sandbox/probe_issue43_physical_mpi.py \
      --output-root sandbox/outputs/swe_moving_tank/issue43_eps_mpi2_smoke

The SAME untouched physical model, degree, viscosity form and BDF
integrator are used as in the serial accepted run; CLI options select
either the earlier inviscid direct smoke or the qualified viscous resistive-port
configuration. Each rank has its own output folder, avoiding the main
research driver's shared CSV/JSON/NPZ writers racing under MPI.
The existing tank driver exports full FE states once from rank zero;
the probe compares them with an independently qualified serial
native_states.npz of the SAME viscosity formulation. This is an
original-DAE/BDF and full-FE coefficient parity gate, not a separate
physical mass/energy/wall integral audit.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from mpi4py import MPI

from swe_moving_tank_scrimp import (Physics, create_scrimp_system,
                                    save_native_states, canonical_viscosity_form)


def require(result, condition, message):
    if not condition:
        raise RuntimeError(f"{message}; result={result}")



def check_accepted_state_parity(t, z, t_ref, z_ref, *, atol=1e-9, rtol=1e-9):
    """Fail closed on different FE time grids, DOF layouts or coefficients.

    Both trajectories are FULL accepted SCRIMP global state snapshots
    (not visualization samples). Per-entry criterion mirrors np.allclose:
    abs(z-z_ref) <= atol + rtol*abs(z_ref).
    This is an external parity diagnostic, not a DAE tolerance change.
    """
    t = np.asarray(t, dtype=np.float64)
    z = np.asarray(z, dtype=np.float64)
    t_ref = np.asarray(t_ref, dtype=np.float64)
    z_ref = np.asarray(z_ref, dtype=np.float64)
    if (t.ndim != 1 or t_ref.ndim != 1 or z.ndim != 2 or z_ref.ndim != 2
            or not len(t) or z.shape[0] != len(t)
            or z_ref.shape[0] != len(t_ref) or z.shape != z_ref.shape
            or not all(np.isfinite(a).all() for a in (t,z,t_ref,z_ref))
            or not np.all(np.diff(t) > 0) or not np.all(np.diff(t_ref) > 0)):
        raise RuntimeError("Physical MPI FE state parity: shape/time/finite invalid")
    if not np.allclose(t, t_ref, rtol=0., atol=1e-12):
        raise RuntimeError("Physical MPI FE state parity: accepted time grids differ")
    diff = np.abs(z-z_ref)
    threshold = atol + rtol*np.abs(z_ref)
    failed = diff > threshold
    worst = float(np.max(diff))
    worst_rel = float(np.max(
        diff/np.maximum(np.abs(z_ref),1.0)))
    if np.any(failed):
        time_index, dof_index = np.unravel_index(
            np.argmax(diff / np.maximum(threshold, np.finfo(float).tiny)),
            diff.shape)
        raise RuntimeError(
            f"Physical MPI FE state parity failed: "
            f"max_abs={worst:.9g}, max_scaled={worst_rel:.9g}, "
            f"time_index={time_index}, dof_index={dof_index}, "
            f"delta={diff[time_index,dof_index]:.9g}, "
            f"allowed={threshold[time_index,dof_index]:.9g}")
    return {"max_abs_dof_difference":worst,
            "max_scaled_dof_difference":worst_rel,
            "atol":float(atol), "rtol":float(rtol),
            "states":int(len(t)), "dofs":int(z.shape[1])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--reference-state-file", type=Path,
                        help="Previously qualified MPI=1 native_states.npz "
                             "of the SAME viscosity formulation")
    parser.add_argument("--viscosity-form",
                        choices=("direct", "resistive_port", "pfem"),
                        default="direct")
    parser.add_argument("--nu", type=float, default=0.0)
    parser.add_argument("--mesh-size", type=float, default=0.025)
    parser.add_argument("--dt", type=float, default=0.0005)
    parser.add_argument("--final-time", type=float, default=0.002)
    args = parser.parse_args()
    args.viscosity_form = canonical_viscosity_form(args.viscosity_form)
    if (not all(np.isfinite(x) for x in
                (args.nu, args.mesh_size, args.dt, args.final_time))
            or args.nu < 0 or args.mesh_size <= 0
            or args.dt <= 0 or args.final_time <= 0):
        parser.error("nu must be nonnegative and mesh/dt/final-time positive")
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

    cfg = Physics(nu=args.nu)
    model = create_scrimp_system(
        cfg, mesh_size=args.mesh_size, final_time=args.final_time,
        dt=args.dt, equilibrium=False, output=output, scheme="bdf",
        algebraic_init=True, degree_h=2, degree_u=2,
        quadrature_order=9, viscosity_form=args.viscosity_form)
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
    # This original moving-tank model has two hidden constraints in
    # both tested formulations; the explicit resistive port adds *regular*
    # algebraic equations, not additional hidden constraints. Avoid
    # hardcoded total FE/DAE sizes so mesh and formulation may vary.
    expected_nullity = 2
    dofs = int(init["dofs"])
    algebraic_dofs = int(init["algebraic_dofs"])
    differential_dofs = int(init["differential_dofs"])
    require(init, dofs == algebraic_dofs + differential_dofs,
            "Original physical differential/algebraic DOF partition inconsistent")
    require(init, reduced.get("nullity_jaa") == expected_nullity,
            "Physical hidden-constraint dimension differs from serial oracle")
    require(init, reduced.get("reduced_size") == differential_dofs + expected_nullity,
            "Physical reduced KKT dimension differs from original DAE layout")
    if args.viscosity_form == "resistive_port":
        require(init,
                reduced.get("nullspace_polishing", {}).get("enabled") is True,
                "Resistive-port viscosity test must certify opt-in nullspace polishing")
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
            or not np.isclose(t[-1], args.final_time,
                               rtol=0., atol=1e-10)):
        raise RuntimeError(f"PETSc accepted time history invalid on rank {rank}: {t}")

    # SCRIMP's in-memory trajectory backend retains the full GetFEM
    # state vector on every rank. This is a tiny RESEARCH comparison;
    # neither solver matrices nor spectral eigenvectors are gathered.
    states = np.stack(
        [np.asarray(z, dtype=np.float64).reshape(-1)
         for z in model.solution["z"]], axis=0)
    if (states.shape != (t.size, dofs)
            or not np.isfinite(states).all()):
        raise RuntimeError(
            f"Physical MPI accepted FE states invalid on rank {rank}: "
            f"{states.shape}")
    state_fingerprint = hashlib.sha256(
        np.ascontiguousarray(states).view(np.uint8)).hexdigest()
    signatures = comm.allgather(state_fingerprint)

    # Measure per-DOF MPI spread (small states only); no rank-only
    # GetFEM calls and no writing by multiple ranks.
    states_min = np.empty_like(states)
    states_max = np.empty_like(states)
    comm.Allreduce(states, states_min, op=MPI.MIN)
    comm.Allreduce(states, states_max, op=MPI.MAX)
    mpi_max_spread = float(np.max(states_max-states_min))
    if mpi_max_spread > 1e-9 + 1e-9*float(np.max(np.abs(states_max))):
        raise RuntimeError(
            f"Physical MPI ranks disagree on complete FE states: "
            f"max_spread={mpi_max_spread:.9g}")

    parity = None
    if args.reference_state_file is not None:
        # Identical on-disk read-only MPI=1 reference on each rank.
        # This is NOT a gather of distributed FE matrices or vectors.
        with np.load(args.reference_state_file, allow_pickle=False) as ref:
            if "time" not in ref.files or "z" not in ref.files:
                raise RuntimeError("Reference archive missing time/z arrays")
            parity = check_accepted_state_parity(
                t, states, ref["time"], ref["z"])

    local = dict(rank=rank, status=init.get("status"),
                 init_full=full, init_tangency=tangent,
                 init_algebraic=algebraic, times=t.tolist(),
                 state_sha256=state_fingerprint,
                 rank_max_spread=mpi_max_spread,
                 parity=parity,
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
            f"formulation={args.viscosity_form} nu={args.nu:.9g} "
            f"dofs={dofs} algebraic={algebraic_dofs} "
            f"nullity={expected_nullity} "
            f"reduced={differential_dofs + expected_nullity} "
            f"states={expected.size} final_time={expected[-1]:.9g} "
            f"max_initial_full={max(x['init_full'] for x in evidence):.9g} "
            f"max_initial_tangency={max(x['init_tangency'] for x in evidence):.9g} "
            f"max_initial_alg={max(x['init_algebraic'] for x in evidence):.9g}",
            flush=True)
        print(
            "PASS_ISSUE43_PHYSICAL_MPI_FE_STATE_CONSISTENCY "
            f"mpi={size} states={len(t)} dofs={states.shape[1]} "
            f"bitwise_equal={len(set(signatures)) == 1} "
            f"max_spread={mpi_max_spread:.9g}",
            flush=True)
        if args.reference_state_file is not None:
            max_abs=max(x["parity"]["max_abs_dof_difference"]
                        for x in evidence)
            max_rel=max(x["parity"]["max_scaled_dof_difference"]
                        for x in evidence)
            print(
                "PASS_ISSUE43_PHYSICAL_MPI_FE_REFERENCE_PARITY "
                f"mpi={size} max_abs={max_abs:.9g} "
                f"max_scaled={max_rel:.9g}",
                flush=True)
        # Reuse the native research driver's established accepted-state
        # writer/format. Only rank zero writes to the shared destination.
        save_native_states(root/"native_states.npz", t, states)
        (root/"mpi_parity_report.json").write_text(
            json.dumps({
                "status":(
                    "PASS_SOLVER_AND_MPI_FE_REFERENCE_PARITY"
                    if args.reference_state_file is not None
                    else "PASS_SOLVER_AND_MPI_FE_CONSISTENCY"),
                "mpi_ranks":size,
                "physical_configuration":{
                    "viscosity_form":args.viscosity_form,
                    "nu":args.nu,
                    "mesh_size":args.mesh_size,
                    "dt":args.dt,
                    "final_time":args.final_time,
                    "degree_h":2,"degree_u":2,"quadrature_order":9,
                },
                "dofs":dofs,
                "algebraic_dofs":algebraic_dofs,
                "reduced_kkt_size":differential_dofs + expected_nullity,
                "reference_state_file":(
                    str(args.reference_state_file)
                    if args.reference_state_file is not None else None),
                "ranks_bitwise_equal":len(set(signatures)) == 1,
                "max_mpi_state_spread":mpi_max_spread,
                "ranks":evidence,
                "caveats":[
                    "Physical field, mass, energy and wall diagnostics not re-evaluated in MPI.",
                    "This does not independently re-evaluate the explicit resistive-port power identity under MPI.",
                    "The numeric EPS shift remains a user-supplied research parameter.",
                ],
            }, indent=2)+"\n", encoding="utf-8")
        print("NOT_YET_QUALIFIED physical MPI mass/energy/wall diagnostics",
              flush=True)


if __name__ == "__main__":
    main()
