# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Compare generic index reduction against an independent closed-wall rest case."""

import sys
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
# Use the checked-out SCRIMP source, not the preinstalled numerical image wheel.
sys.path.insert(0,str(ROOT))
sys.path.insert(0,str(ROOT/"sandbox"))

from sloshing_tank import sloshing_tank, real_array


def main():
    settings=dict(
        walls="closed",mesh_size=.25,
        time_step=.01,save_step=.01,final_time=.02,time_scheme="cn",
    )
    general=sloshing_tank(**settings,initialization="algebraic")
    r=general.initialization_report
    assert r["status"]=="PASS", r
    assert r["strategy"]=="algebraic", r
    assert r["backend"]=="rank_reduced_dense", r
    assert r["differential_initial_exact"]
    assert not r["pseudo_ts_executed"]
    assert r["hidden_constraint_count"]==2, r
    assert r["native_full_initial_residual_l2"] < 1e-8, r
    assert r["differentiated_constraint_residual_l2"] < 1e-8, r
    assert np.max(np.abs(general.get_solution("P")[0])) < 1e-13
    assert np.max(np.abs(general.get_solution("v")[0])) < 1e-13
    assert np.max(np.abs(general.get_solution("alpha_2")[0])) < 1e-13

    # Compare against a separately derived physical KKT as independent
    # numerical control (not called by generic SCRIMP initialization).
    baseline=sloshing_tank(**settings,initialization="algebraic_rest")
    for name in ("alpha_h","alpha_2","P","D","e_h","e_u","e_P",
                 "e_D","v","U_L","U_R","Y_L","Y_R"):
        first=real_array(general.get_solution(name)[0],name).ravel()
        second=real_array(baseline.get_solution(name)[0],name).ravel()
        delta=float(np.max(np.abs(first-second)))
        print(f"t=0 state {name}: max discrepancy {delta:.9e}",flush=True)
        assert delta < 1e-8,(name,delta)
    assert abs(general.sloshing_metrics["energy_balance_error"]-
               baseline.sloshing_metrics["energy_balance_error"])<1e-7
    print("PASS_SLOSHING_GENERIC_ALGEBRAIC_INDEX_REDUCTION",flush=True)


if __name__=="__main__":
    main()
