# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Compare genuine BDF2 physical trajectories after partial-mass correction.

Source-only comparator, consuming archived native GetFEM/PETSc results.
Does not interpret BDF2 as exactly energy-preserving.
"""

import argparse
import json
from pathlib import Path
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    root = args.root
    reports = {}
    fields = {}
    for ranks in (1, 2):
        folder = root / f"result_{ranks}"
        report = json.loads((folder / "shallow_short_physical.json").read_text())
        data = np.load(folder / "shallow_fe_rank0.npz")
        times = np.asarray(data["t"], dtype=float)
        z = np.asarray(data["z"], dtype=float)
        h = np.asarray(data["H"], dtype=float)
        mass = np.asarray(data["mass"], dtype=float)
        power = np.asarray(data["boundary_power"], dtype=float)
        if (report["status"] != "PASS_SHORT_PHYSICAL_TIME_GATE"
                or report["mpi_ranks"] != ranks
                or report["accepted_steps"] != 3
                or report["rejected_steps"] != 0
                or report["nonlinear_solver_failures"] != 0
                or report["production_initializer_report"]["status"] != "PASS"
                or not report["original_prescribed_h0_p0_bitwise"]
                or not report["Hamiltonian_GetFEM_and_registered_agree"]):
            raise AssertionError(f"Native short BDF2 validation failed on MPI={ranks}")
        if (z.ndim != 2 or z.shape[0] != times.size
                or times.size != 4 or z.shape[1] < 100
                or not np.all(np.isfinite(z))
                or not np.all(np.isfinite(h))
                or not np.all(np.isfinite(mass))
                or abs(times[-1] - 3e-4) > 1e-12
                or not np.all(np.diff(times) > 0)):
            raise AssertionError(f"Invalid native FE trajectory MPI={ranks}")
        if abs(report["relative_mass_drift"]) > 1e-5:
            raise AssertionError(f"Mass drift too large MPI={ranks}")
        if abs(report["relative_hamiltonian_drift"]) > 5e-3:
            raise AssertionError(f"Energy drift too large MPI={ranks}")
        if np.max(abs(power)) > 1e-7:
            raise AssertionError(f"Homogeneous boundary control not zero MPI={ranks}")
        evolution = float(np.linalg.norm(z[-1] - z[0]))
        if evolution <= 1e-9:
            raise AssertionError("Vacuous dynamics: final FE state unchanged")
        reports[ranks] = report
        fields[ranks] = (times, z, h, mass, power, evolution)
    t1, z1, h1, m1, p1, evol1 = fields[1]
    t2, z2, h2, m2, p2, evol2 = fields[2]
    if z1.shape != z2.shape or not np.array_equal(t1, t2):
        raise AssertionError("MPI 1/2 native field trajectory mismatch")
    state_parity = float(
        np.linalg.norm(z1 - z2) / max(np.linalg.norm(z1), 1e-14)
    )
    ham_parity = float(np.max(abs(h1 - h2)) / max(abs(h1[0]), 1e-14))
    mass_parity = float(np.max(abs(m1 - m2)) / max(abs(m1[0]), 1e-14))
    if (state_parity > 1e-5 or ham_parity > 1e-5 or mass_parity > 1e-5):
        raise AssertionError(
            f"Native MPI1/MPI2 parity failed: state={state_parity}, "
            f"H={ham_parity}, mass={mass_parity}"
        )
    result = {
        "status": "PASS_PARTIAL_DT_PHYSICAL_BDF2_MPI1_MPI2",
        "model": "full inviscid canonical shallow_water.py with dt_variables=(p,)",
        "time_integrator": "BDF2", "dt": 1e-4, "t_final": 3e-4,
        "accepted_steps": 3, "dofs": int(z1.shape[1]),
        "mpi1": {
            "relative_mass_drift": reports[1]["relative_mass_drift"],
            "relative_hamiltonian_drift": reports[1]["relative_hamiltonian_drift"],
            "max_abs_boundary_power": reports[1]["maximum_abs_boundary_power"],
            "max_energy_balance_error_normalized_H0":
                reports[1]["max_relative_energy_balance_to_H0"],
            "full_FE_state_evolution_norm": evol1,
        },
        "mpi2": {
            "relative_mass_drift": reports[2]["relative_mass_drift"],
            "relative_hamiltonian_drift": reports[2]["relative_hamiltonian_drift"],
            "max_abs_boundary_power": reports[2]["maximum_abs_boundary_power"],
            "max_energy_balance_error_normalized_H0":
                reports[2]["max_relative_energy_balance_to_H0"],
            "full_FE_state_evolution_norm": evol2,
        },
        "MPI_FE_trajectory_relative_difference": state_parity,
        "MPI_Hamiltonian_relative_difference": ham_parity,
        "MPI_mass_relative_difference": mass_parity,
        "exact_discrete_energy_conservation_claimed": False,
        "viscous_rotating_Y0_model_qualified": False,
    }
    (root / "physical_comparison.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
