# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Native IFunction validation of the opt-in closed-wall rest initializer."""

import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sandbox"))
from sloshing_tank import extract_series, sloshing_tank


def main():
    from petsc4py import PETSc

    tank = sloshing_tank(
        walls="closed",
        initialization="algebraic_rest",
        mesh_size=0.25,
        time_step=0.01,
        save_step=0.01,
        final_time=0.02,
        time_scheme="cn",
    )
    report = tank.sloshing_algebraic_rest_report
    assert report["no_pseudo_time"]
    assert report["kkt_residual_l2"] < 1e-10
    assert report["wall_acceleration_residual"] < 1e-10

    # After TS.solve(), SCRIMP enables all GetFEM bricks for inspection.
    # An external IFunction call must disable them first: otherwise a
    # later tangent_mass assembly wrongly includes constitutive bricks.
    tank.disable_all_bricks()
    model = tank.gf_model
    t0 = float(tank.solution["t"][0])
    assert abs(t0) < 1e-14
    z0 = np.asarray(tank.solution["z"][0], dtype=float)
    z = tank.tangent_stiffness.createVecRight()
    zd = z.duplicate()
    residual = tank.F.duplicate()
    mass_action = tank.tangent_mass.createVecLeft()
    try:
        lo, hi = z.getOwnershipRange()
        if hi > lo:
            z.setValues(
                np.arange(lo, hi, dtype=PETSc.IntType), z0[lo:hi]
            )
        z.assemble()
        zd.set(0.)
        j, n = model.interval_of_variable("alpha_2")
        qdot = np.asarray(report["alpha_2_dot"], dtype=float)
        assert len(qdot) == n
        zd.setValues(
            np.arange(j, j + n, dtype=PETSc.IntType), qdot
        )
        zd.assemble()

        # True physical DAE equations, including boundary reactions.
        tank.IFunction(None, t0, z, zd, residual)
        native = float(residual.norm())
        print(f"Native initial IFunction residual: {native:.12e}")
        assert native < 1e-8, native

        # No spurious time derivatives in algebraic equations.
        tank.tangent_mass.mult(zd, mass_action)
        algebraic = (
            "e_h", "e_u", "e_P", "e_D", "v",
            "U_L", "Y_L", "U_R", "Y_R",
        )
        for name in algebraic:
            start, count = model.interval_of_variable(name)
            rows = np.arange(
                start, start + count, dtype=PETSc.IntType
            )
            block = mass_action.getValues(rows)
            norm = float(np.linalg.norm(block))
            assert norm < 1e-11, (name, norm)
        print("PASS algebraic rows of selective mass have zero qdot action")
    finally:
        z.destroy()
        zd.destroy()
        residual.destroy()
        mass_action.destroy()

    # Real interpolation of the native FE boundary velocity traces.
    extract_series(tank, samples=31)
    assert tank.sloshing_metrics["wall_velocity_max"] < 1e-8
    print(
        "PASS_SLOSHING_CLOSED_WALL_ALGEBRAIC_REST_DAE", flush=True
    )


if __name__ == "__main__":
    main()
