# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Compare three genuine corrected nonlinear SWE physical BDF2 step sizes.

No reference solution or formal convergence order is assumed. The output
reports final FE differences, observed ratios, mass and energy balances
for subsequent scientific review.
"""

import argparse
import json
from pathlib import Path
import numpy as np


DT = {"coarse": 1.e-4, "medium": 5.e-5, "fine": 2.5e-5}
T_FINAL = 3.e-4


def load(root, key):
    directory = root / key
    report = json.loads((directory / "shallow_short_physical.json").read_text())
    data = np.load(directory / "shallow_fe_rank0.npz")
    z = np.asarray(data["z"], dtype=float)
    times = np.asarray(data["t"], dtype=float)
    H = np.asarray(data["H"], dtype=float)
    mass = np.asarray(data["mass"], dtype=float)
    powers = np.asarray(data["boundary_power"], dtype=float)
    steps = int(round(T_FINAL / DT[key]))
    if (report["status"] != "PASS_SHORT_PHYSICAL_TIME_GATE"
            or report["mpi_ranks"] != 1
            or report["accepted_steps"] != steps
            or report["rejected_steps"] or report["nonlinear_solver_failures"]
            or not report["production_initializer_report"]["differential_initial_exact"]
            or not report["original_prescribed_h0_p0_bitwise"]
            or not report["Hamiltonian_GetFEM_and_registered_agree"]
            or len(times) != steps+1
            or abs(times[-1] - T_FINAL) > 1e-12
            or not np.all(np.diff(times) > 0)
            or z.ndim != 2 or z.shape[0] != len(times)
            or z.shape[1] < 100
            or not all(np.all(np.isfinite(a)) for a in (z,H,mass,powers))):
        raise AssertionError(f"Invalid corrected native BDF2 {key} evidence")
    return report, z, times, H, mass, powers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    root = args.root
    records = {name: load(root,name) for name in DT}
    original = records["coarse"][1][0]
    for name in ("medium","fine"):
        candidate = records[name][1][0]
        if candidate.shape != original.shape or not np.array_equal(candidate,original):
            raise AssertionError(f"Original initial FE state changed on {name}")
    states = {name: record[1][-1] for name,record in records.items()}
    norm = max(1., float(np.linalg.norm(states["fine"])))
    delta_cm = float(np.linalg.norm(states["coarse"]-states["medium"])/norm)
    delta_mf = float(np.linalg.norm(states["medium"]-states["fine"])/norm)
    ratio = delta_cm/max(delta_mf,1e-30)
    summary = {
        "status": "AUDITED_PARTIAL_DT_SWE_BDF2_THREE_GRID",
        "model": "canonical corrected inviscid SWE; real physical BDF2",
        "mpi_ranks": 1,
        "final_physical_time": T_FINAL,
        "dofs": int(states["fine"].size),
        "time_steps": {},
        "final_FE_L2_relative_coarse_vs_medium": delta_cm,
        "final_FE_L2_relative_medium_vs_fine": delta_mf,
        "FE_difference_ratio_coarse_medium_over_medium_fine": ratio,
        "observed_order_if_asymptotic": (
            float(np.log2(ratio)) if ratio>0 else None
        ),
        "nonvacuous_final_state": all(
            np.linalg.norm(states[name] - original)>1e-8 for name in DT
        ),
        "formal_BDF2_order_qualified": False,
        "exact_discrete_energy_conservation_claimed": False,
        "spatial_convergence_qualified": False,
    }
    for name, (report, z, times, H, mass, power) in records.items():
        summary["time_steps"][name] = {
            "dt": DT[name], "accepted_steps": int(report["accepted_steps"]),
            "relative_mass_drift": float(report["relative_mass_drift"]),
            "relative_H_drift_to_H0": float(report["relative_hamiltonian_drift"]),
            "final_signed_H_drift_to_H0": float((H[-1]-H[0])/H[0]),
            "max_abs_boundary_power": float(np.max(np.abs(power))),
            "relative_energy_balance_defect_to_H0":
                float(report["max_relative_energy_balance_to_H0"]),
        }
    if not summary["nonvacuous_final_state"]:
        raise AssertionError("Vacuous FE trajectories")
    if not np.isfinite(delta_cm + delta_mf + ratio):
        raise FloatingPointError("Nonfinite temporal refinement metric")
    (root/"refinement_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2),flush=True)


if __name__ == "__main__":
    main()
