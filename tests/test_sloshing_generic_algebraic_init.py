# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Native validation of SCRIMP's generic 'algebraic' on closed-wall sloshing."""

import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "sandbox"))

from sloshing_tank import sloshing_tank, real_array


def main():
    from petsc4py import PETSc
    from scrimp.utils.dae_initialization import _intervals

    tank = sloshing_tank(
        walls="closed", initialization="algebraic",
        mesh_size=.25, time_step=.01, save_step=.01,
        final_time=.02, time_scheme="cn",
    )
    report = tank.initialization_report
    assert report["status"] == "PASS", report
    assert report["strategy"] == "algebraic", report
    assert report["backend"] == "rank_reduced_dense", report
    assert report["differential_initial_exact"]
    assert not report["pseudo_ts_executed"]
    assert report["hidden_constraint_count"] == 2, report
    assert report["native_full_initial_residual_l2"] < 1e-8, report
    assert report["differentiated_constraint_residual_l2"] < 1e-8, report

    # Physics-specific regression evidence independent of generic core:
    # these expected initial wall reactions were obtained before the
    # index-reduced projector existed, from a separate CG1 KKT analysis.
    yl = float(real_array(tank.get_solution("Y_L")[0], "Y_L").ravel()[0])
    yr = float(real_array(tank.get_solution("Y_R")[0], "Y_R").ravel()[0])
    assert abs(yl - .0030077194242366) < 1e-8, yl
    assert abs(yr - .0005509445136772) < 1e-8, yr
    for name in ("alpha_2", "P", "D", "v", "e_u"):
        vals = real_array(tank.get_solution(name)[0], name)
        assert np.max(np.abs(vals)) < 1e-11, name

    # Independent production-IFunction check of the actual initial
    # *state and derivative*, not just the projector's report.
    tank.disable_all_bricks()
    model = tank.gf_model
    n, dynamic, a = _intervals(
        tank, allow_nonlinear=True, allow_lumped=True,
        allow_substituted=True,
    )
    d = np.sort(np.concatenate([
        np.arange(i, i+w) for i,w in dynamic.values()
    ]))
    zd0 = np.zeros(n)
    zd0[d] = np.asarray(report["initial_dynamic_rate"])
    zd0[a] = np.asarray(report["initial_algebraic_rate"])
    state = np.asarray(tank.solution["z"][0], dtype=float)
    z = tank.tangent_stiffness.createVecRight()
    zd = z.duplicate()
    residual = tank.F.duplicate()
    try:
        index = np.arange(n, dtype=PETSc.IntType)
        z.setValues(index, state)
        z.assemble()
        zd.setValues(index, zd0)
        zd.assemble()
        tank.IFunction(None, float(tank.solution["t"][0]), z, zd, residual)
        actual = float(residual.norm())
        print(f"Native initial IFunction residual: {actual:.12e}")
        assert actual < 1e-8, actual
    finally:
        z.destroy()
        zd.destroy()
        residual.destroy()
    print("PASS_SLOSHING_GENERIC_ALGEBRAIC_INDEX_REDUCTION", flush=True)


if __name__ == "__main__":
    main()
