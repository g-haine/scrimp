# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Issue #39 — native short full PETSc TS comparison, not just IFunction.

The real closed-wall tank couples FE shallow water and tank ODE through
a nonlinear selective dt mass. This compares the matrix+FD default to
the new opt-in weak mass action/analytic tangent using the SAME
initialization, force, viscosity, CN steps and MPI layout.
"""

import os
import sys
import time
from pathlib import Path
from unittest.mock import patch

import numpy as np
from mpi4py import MPI

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
sys.path.insert(0,str(ROOT / "sandbox"))

import scrimp as S
from sloshing_tank import sloshing_tank


def simulation(mode):
    with patch.dict(
        os.environ, {"SCRIMP_NONLINEAR_MASS_WEAK": mode}
    ):
        start=time.perf_counter()
        tank=sloshing_tank(
            walls="closed",initialization="algebraic",
            mesh_size=.25,time_step=.01,save_step=.01,
            final_time=.02,time_scheme="cn",
        )
        elapsed=time.perf_counter()-start
        state=np.asarray(tank.solution["z"]).real.copy()
        times=np.asarray(tank.solution["t"],dtype=float).copy()
        report=dict(tank.initialization_report)
        metrics=dict(tank.sloshing_metrics)
        backend=getattr(tank,"_weak_mass_backend",None)
        phase=getattr(tank,"_profile_phase",None)
        return state,times,report,metrics,backend,phase,elapsed,tank


def main():
    mpi=MPI.COMM_WORLD
    reference=simulation("0")
    accelerated=simulation("1")
    z0,t0,init0,metrics0,_,_,time0,_=reference
    z1,t1,init1,metrics1,backend,phase,time1,_=accelerated
    assert init0["status"]==init1["status"]=="PASS", (init0,init1)
    assert init0["differential_initial_exact"]
    assert init1["differential_initial_exact"]
    assert backend is not None, "Direct weak mass was not selected in TS"
    assert phase=="main",phase
    np.testing.assert_array_equal(t1,t0)
    assert len(t1)>=3,(t0,t1)
    trajectory_error=float(np.max(np.abs(z1-z0)))
    if trajectory_error>3e-8:
        raise AssertionError(
            f"Full physical TS differs from qualified FD baseline: "
            f"{trajectory_error:.9e}"
        )
    for name in (
        "mass_error","constraint_error",
        "impulse_exact_error","energy_balance_error",
    ):
        delta=abs(metrics0[name]-metrics1[name])
        if delta>3e-8:
            raise AssertionError((name,metrics0[name],metrics1[name]))
    if mpi.rank==0:
        print(
            "PASS_ISSUE39_WEAK_MASS_FULL_TS "
            f"ranks={mpi.size} saved={len(t1)} "
            f"max_state_difference={trajectory_error:.12e} "
            f"baseline_total_seconds={time0:.6f} "
            f"weak_total_seconds={time1:.6f} "
            "timing_scope=short_fe_ode_solve_not_performance_benchmark",
            flush=True,
        )


if __name__=="__main__":
    main()
