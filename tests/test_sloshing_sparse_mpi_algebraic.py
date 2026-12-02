# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Native serial/MPI sparse DAE initial projection, no global dense SVD."""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
from mpi4py import MPI

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "sandbox"))

os.environ["SCRIMP_DAE_ALGEBRAIC_BACKEND"] = "sparse"

from sloshing_tank import real_array, sloshing_tank


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mesh-size", type=float, default=.25)
    args = parser.parse_args()
    mpi = MPI.COMM_WORLD
    print(f"SPARSE/MPI RANK {mpi.rank}/{mpi.size} start",flush=True)
    tank = sloshing_tank(
        walls="closed", initialization="algebraic",
        mesh_size=args.mesh_size, time_step=.01, save_step=.01,
        final_time=.02, time_scheme="cn",
    )
    report = tank.initialization_report
    assert report["status"] == "PASS", report
    assert report["backend"] == "sparse_mpi_index_reduced", report
    assert report["sparse"]
    method = os.environ.get("SCRIMP_DAE_SPARSE_KSP", "gmres")
    assert report["sparse_ksp_type"] == method, report
    assert report["mpi_ranks"] == mpi.size
    assert report["differential_initial_exact"]
    assert not report["pseudo_ts_executed"]
    assert report["native_full_initial_residual_l2"] < 1e-8, report
    assert report["differentiated_constraint_residual_l2"] < 1e-8, report
    assert report["sparse_ksp_residual_l2"] < 1e-8, report
    yl = float(real_array(tank.get_solution("Y_L")[0], "Y_L").ravel()[0])
    yr = float(real_array(tank.get_solution("Y_R")[0], "Y_R").ravel()[0])
    if abs(args.mesh_size - .25) < 1e-12:
        assert abs(yl - .0030077194242366) < 1e-7, yl
        assert abs(yr - .0005509445136772) < 1e-7, yr
    assert np.isfinite(yl) and np.isfinite(yr)
    for name in ("alpha_2", "P", "D", "v", "e_u"):
        vals = real_array(tank.get_solution(name)[0], name)
        assert np.max(np.abs(vals)) < 1e-8, name
    if mpi.rank == 0:
        print(
            "PASS_SLOSHING_SPARSE_MPI_ALGEBRAIC "
            f"ranks={mpi.size} full={report['native_full_initial_residual_l2']:.3e} "
            f"solver={method} mesh={args.mesh_size} "
            f"KSP={report['sparse_ksp_iterations']} "
            f"augmented_nnz={report['sparse_augmented_nnz']}",
            flush=True,
        )


if __name__ == "__main__":
    main()
