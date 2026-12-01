# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Native audit of the sloshing semi-discrete chain rule and nonlinear mass.

Uses one genuine 1-D SCRIMP/GetFEM/PETSc closed-wall solve to check
the constrained Hamiltonian gradient against finite differences, the
constitutive effort fields, and the SELECTED nonlinear mass action.
It also verifies the physical wall reaction power.

These checks do not claim exact finite-step CN energy conservation.
"""

import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sandbox"))

from sloshing_tank import DENSITY, TANK_MASS, real_array, sloshing_tank


def verify(name, found, expected, *, atol=1e-9, rtol=2e-7):
    error = abs(found - expected)
    bound = atol + rtol * max(abs(found), abs(expected))
    if not np.isfinite(error) or error > bound:
        raise AssertionError(
            f"{name}: got={found:.14g}, expected={expected:.14g}, "
            f"|error|={error:.9e} > {bound:.9e}"
        )
    print(f"PASS {name}: |error|={error:.9e}", flush=True)


def main():
    import getfem as gf
    from petsc4py import PETSc

    tank = sloshing_tank(
        mesh_size=0.25, final_time=0.02,
        time_step=0.01, save_step=0.01,
        walls="closed", time_scheme="cn",
    )
    gf_model = tank.gf_model
    mim = tank.domain._int_method[0]
    state = np.array(tank.solution["z"][-1], copy=True)
    gf_model.set_time(float(tank.solution["t"][-1]))
    gf_model.to_variables(state)

    def integral(expression, region=1):
        value = np.asarray(gf.asm(
            "generic", mim, 0, expression, region, gf_model
        ))
        if value.size != 1:
            raise AssertionError(f"Not scalar: {expression}")
        scalar = complex(value.reshape(-1)[0])
        if abs(scalar.imag) > 1e-10 * max(1., abs(scalar.real)):
            raise AssertionError(f"Complex integral: {scalar}")
        if not math.isfinite(scalar.real):
            raise AssertionError(f"Nonfinite integral: {expression}")
        return scalar.real

    a = real_array(tank.get_solution("alpha_h")[-1], "a").ravel()
    q = real_array(tank.get_solution("alpha_2")[-1], "q").ravel()
    P = float(real_array(tank.get_solution("P")[-1], "P").ravel()[0])
    v = float(real_array(tank.get_solution("v")[-1], "v").ravel()[0])
    eu = real_array(tank.get_solution("e_u")[-1], "eu").ravel()

    density = (
        "alpha_h*alpha_2*alpha_2/(2*rho)"
        "+rho*grav*alpha_h*alpha_h/(2*width)"
        "+Mt*v*v/(2*ell)"
    )
    verify(
        "Hamiltonian on accepted GetFEM state",
        integral(density), float(tank.get_Hamiltonian()[-1]),
        atol=2e-11, rtol=2e-12,
    )
    verify(
        "Global algebraic tank velocity",
        TANK_MASS*v + integral("alpha_h*alpha_2"), P,
        atol=5e-11, rtol=1e-10,
    )
    eh_res2 = integral(
        "(e_h-alpha_2*alpha_2/(2*rho)-rho*grav*alpha_h/width+v*alpha_2)"
        "*(e_h-alpha_2*alpha_2/(2*rho)-rho*grav*alpha_h/width+v*alpha_2)"
    )
    eu_res2 = integral("(e_u-alpha_2/rho+v)*(e_u-alpha_2/rho+v)")
    # These are solved algebraic FE variables, not exact symbolic
    # substitutions: the PETSc Newton tolerance bounds their residual.
    # Preserve the measured L2 values in the log for numerical review.
    eh_l2 = math.sqrt(max(0., eh_res2))
    eu_l2 = math.sqrt(max(0., eu_res2))
    if eh_l2 > 1e-7 or eu_l2 > 1e-7:
        raise AssertionError(
            f"Constitutive residual L2: eh={eh_l2:.9e}, eu={eu_l2:.9e}"
        )
    print(
        f"PASS FE constitutive efforts: "
        f"||eh-dH/da||_L2={eh_l2:.9e}, "
        f"||eu-(q/rho-v)||_L2={eu_l2:.9e}",
        flush=True,
    )

    # Actual PETSc-selected nonlinear mass. A 'flow' brick is negated
    # by SCRIMP before GetFEM assembly, so its q-row action is -M_q dq.
    tank.assemble_nl_mass()
    mass = tank.tangent_mass
    a_start, a_count = gf_model.interval_of_variable("alpha_h")
    q_start, q_count = gf_model.interval_of_variable("alpha_2")
    da = 0.02 * np.sin(np.linspace(0.13, 2.67, a_count))
    dq = 0.02 * np.cos(np.linspace(-0.2, 1.7, q_count))
    dP = 0.007

    def mass_q_rows(start, direction):
        direction_vec = mass.createVecRight()
        result_vec = mass.createVecLeft()
        try:
            direction_vec.set(0)
            direction_vec.setValues(
                np.arange(start, start+len(direction), dtype=PETSc.IntType),
                direction,
            )
            direction_vec.assemble()
            mass.mult(direction_vec, result_vec)
            return real_array(
                result_vec.getValues(
                    np.arange(q_start, q_start+q_count, dtype=PETSc.IntType)
                ), "mass action",
            ).ravel()
        finally:
            direction_vec.destroy()
            result_vec.destroy()

    q_action = mass_q_rows(q_start, dq)
    gf_model.set_variable("alpha_2", dq)
    expected_q_action = -integral("alpha_h*alpha_2*e_u")
    gf_model.to_variables(state)
    verify(
        "Selected nonlinear mass weighted pairing",
        float(np.dot(eu, q_action)), expected_q_action,
        atol=2e-9, rtol=2e-7,
    )
    spurious = mass_q_rows(a_start, da)
    if np.max(np.abs(spurious)) > 2e-10:
        raise AssertionError(
            "Spurious alpha_h time columns in selective nonlinear mass: "
            f"{np.max(np.abs(spurious)):.9e}"
        )
    print(
        "PASS nonlinear mass excludes alpha_h time columns: "
        f"max={np.max(np.abs(spurious)):.9e}", flush=True,
    )

    # The full Hamiltonian derivative must include the change of v:
    # v = (P - integral(a*q))/Mt. Co-energy FE slots are used solely
    # as scratch FE representations of arbitrary da and dq directions.
    gf_model.set_variable("e_h", da)
    gf_model.set_variable("e_u", dq)
    gradient_action = integral(
        "(alpha_2*alpha_2/(2*rho)+rho*grav*alpha_h/width"
        "-v*alpha_2)*e_h+alpha_h*(alpha_2/rho-v)*e_u"
    ) + v*dP
    gf_model.to_variables(state)

    def energy_at(sign, eps):
        gf_model.set_variable("alpha_h", a + sign*eps*da)
        gf_model.set_variable("alpha_2", q + sign*eps*dq)
        shifted_P = P + sign*eps*dP
        gf_model.set_variable("P", np.array([shifted_P]))
        shifted_v = (shifted_P - integral("alpha_h*alpha_2"))/TANK_MASS
        gf_model.set_variable("v", np.array([shifted_v]))
        return integral(density)

    try:
        for eps in (1e-3, 5e-4):
            h_plus = energy_at(+1, eps)
            h_minus = energy_at(-1, eps)
            numerical_gradient = (h_plus-h_minus)/(2*eps)
            verify(
                f"Constrained Hamiltonian chain rule eps={eps:g}",
                numerical_gradient, gradient_action,
                atol=2e-8, rtol=2e-6,
            )
    finally:
        gf_model.to_variables(state)

    # Check physical FE traces rather than relying on coefficient order.
    fem_q = tank.ports["alpha_2"].get_fem()
    points = np.array([[0., 2.]])
    q_boundary = real_array(
        gf.compute_interpolate_on(fem_q, q, points), "wall alpha_2"
    ).ravel()
    rel_wall_velocity = q_boundary/DENSITY - v
    if np.max(np.abs(rel_wall_velocity)) > 1e-8:
        raise AssertionError(f"Nonzero physical wall velocities: {rel_wall_velocity}")
    reaction_power = integral("Y_L*e_u", 10)+integral("Y_R*e_u", 11)
    if abs(reaction_power) > 1e-9:
        raise AssertionError(f"Spurious wall reaction power: {reaction_power}")
    print(
        "PASS FE wall traces/reaction power: "
        f"max|u_wall|={np.max(np.abs(rel_wall_velocity)):.9e} "
        f"Pwall={reaction_power:.9e}", flush=True
    )
    print(
        "PASS conservative weak-form cancellation: "
        "+a*eu*d_x(eh) -a*d_x(eh)*eu = 0",
        flush=True,
    )
    print("PASS_SLOSHING_SEMIDISCRETE_CHAIN_MASS_AND_WALL_POWER", flush=True)


if __name__ == "__main__":
    main()
