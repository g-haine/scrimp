# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Native validation of the opt-in algebraic rest DAE initialization."""

import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"sandbox"))
from sloshing_tank import sloshing_tank, extract_series


def main():
    from petsc4py import PETSc
    tank=sloshing_tank(
        walls="closed",initialization="algebraic_rest",
        mesh_size=.25,time_step=.01,save_step=.01,final_time=.02,
        time_scheme="cn",
    )
    report=tank.sloshing_algebraic_rest_report
    model=tank.gf_model
    # DPHS re-enables all GetFEM bricks after TS.solve() for user inspection.
    # A standalone IFunction audit MUST restore the callback contract:
    # selectively enable only dt bricks during mass assembly, never the
    # entire post-solve model (else the tangent contains constitutive rows).
    tank.disable_all_bricks()
    assert report["kkt_residual_l2"] < 1e-10
    assert report["wall_acceleration_residual"] < 1e-10
    z0=np.asarray(tank.solution["z"][0],dtype=float)
    z=tank.tangent_stiffness.createVecRight()
    zd=z.duplicate()
    residual=tank.F.duplicate()
    try:
        lo,hi=z.getOwnershipRange()
        if hi>lo:
            z.setValues(np.arange(lo,hi,dtype=PETSc.IntType),z0[lo:hi])
        z.assemble()
        zd.set(0.)
        j,n=tank.gf_model.interval_of_variable("alpha_2")
        qdot=np.asarray(report["alpha_2_dot"],dtype=float)
        assert len(qdot)==n
        zd.setValues(np.arange(j,j+n,dtype=PETSc.IntType),qdot)
        zd.assemble()
        tank.IFunction(None,float(tank.solution["t"][0]),z,zd,residual)
        native=float(residual.norm())
        print(f"Native initial IFunction residual: {native:.12e}")
        print(
            "Predicted Y and tank acceleration:",report["wall_reactions"],
            report["tank_acceleration"], flush=True,
        )
        mass_action=tank.tangent_mass.createVecLeft()
        zero_residual=residual.duplicate()
        try:
            tank.tangent_mass.mult(zd,mass_action)
            zero_rates=zd.duplicate()
            try:
                zero_rates.set(0.)
                tank.IFunction(None,float(tank.solution["t"][0]),z,zero_rates,zero_residual)
            finally:
                zero_rates.destroy()
            for name in ("alpha_h","alpha_2","e_u","v","Y_L","Y_R"):
                idx,nloc=model.interval_of_variable(name)
                rows=np.arange(idx,idx+nloc,dtype=PETSc.IntType)
                print(
                    "INITIAL DIAG",name,
                    "z0 norm",np.linalg.norm(z.getValues(rows)),
                    "zd norm",np.linalg.norm(zd.getValues(rows)),
                    "mass action norm",np.linalg.norm(mass_action.getValues(rows)),
                    "Fzero norm",np.linalg.norm(zero_residual.getValues(rows)),
                    "Fwith norm",np.linalg.norm(residual.getValues(rows)),
                    flush=True,
                )
        finally:
            mass_action.destroy()
            zero_residual.destroy()
        for name in (
            "alpha_h","alpha_2","P","D","e_h","e_u","e_P",
            "e_D","v","U_L","Y_L","U_R","Y_R",
        ):
            i,count=model.interval_of_variable(name)
            subset=np.asarray(
                residual.getValues(np.arange(i,i+count,dtype=PETSc.IntType))
            )
            print(
                f"INITIAL RESIDUAL {name}: l2={np.linalg.norm(subset):.12e} "
                f"vector={subset.tolist()}",
                flush=True,
            )
        assert native<1e-8, native
    finally:
        z.destroy()
        zd.destroy()
        residual.destroy()
    extract_series(tank,samples=31)
    assert tank.sloshing_metrics["wall_velocity_max"]<1e-8
    print("PASS_SLOSHING_CLOSED_WALL_ALGEBRAIC_REST_DAE",flush=True)


if __name__=="__main__":
    main()
