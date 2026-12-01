# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""One-file, extensively commented teaching example: a fluid in a moving tank.

THIS FILE DOES THE WHOLE JOB:
    1. Describe the *original* physical variables and the energy.
    2. Build the coupled 1-D fluid PDE + rigid-tank ODE in SCRIMP 1.3.1.
    3. Integrate with PETSc Crank--Nicolson (or optional BDF2).
    4. Extract *computed* GetFEM fields and physical energy diagnostics.
    5. Save an NPZ, a balance CSV, a PNG, and an animated GIF.
    6. Reload an NPZ and generate its GIF again, without SCRIMP/ffmpeg.
    7. Run a tiny solver-independent self-test of the visualization.

Original formulation: SWE_Tank.pdf, Section 1.2 and equation (I.3),
including the state-dependent mass form in Section 1.3, p. 5.
The older sandbox/sloshing_tank.py used conservative momentum
    mom = alpha_h * alpha_2,
in part to avoid the historically problematic nonlinear mass matrix.
This version instead uses the original *nonconservative* state alpha_2.
The selective nonlinear-mass API (available since SCRIMP 1.3.1) makes this possible:
    alpha_h * d_t(alpha_2)   (RIGHT),
    d_t(alpha_h * alpha_2)   (WRONG for this particular PDE).

MATHEMATICAL STATE VARIABLES (the notation follows the document):
    alpha_h(x,t) = b * h(x,t)                fluid section area [m^2]
    alpha_2(x,t) = rho * (u(x,t) + v(t))     absolute velocity times rho
    P(t) = Mt*v(t) + integral(alpha_h*alpha_2) dx
    D(t)                                    rigid-tank horizontal position

ADDITIONAL ALGEBRAIC UNKNOWN:
    v(t) = [P(t) - integral(alpha_h*alpha_2)dx] / Mt

CO-ENERGY VARIABLES, using the *alpha_h-weighted* alpha_2 pairing:
    e_h = alpha_2^2/(2*rho) + rho*g*alpha_h/b - v*alpha_2
    e_u = alpha_2/rho - v = u               fluid velocity RELATIVE to tank
    e_P = v                                 tank velocity
    e_D = 0                                 no elastic tank potential

THE ORIGINAL EQUATIONS ARE:
    d_t(alpha_h) = -d_x(alpha_h*e_u)
    alpha_h*d_t(alpha_2) = -alpha_h*d_x(e_h)
                         + d_x(rho*nu*alpha_h*d_x(e_u))
    d_t(P) = F_ext(t)
    d_t(D) = v

ENERGY:
    H = integral(alpha_h*alpha_2^2/(2*rho)
                 + rho*g*alpha_h^2/(2*b)) dx + Mt*v^2/2

RESEARCH STATUS / PHYSICAL WARNING:
    --walls open (the backward-compatible default) retains the historical
    weak forms without independently enforced impermeability.
    --walls closed adds two boundary Lagrange-multiplier port pairs to
    enforce e_u = alpha_2/rho-v = 0 at x=0 and x=L.
    Both modes report measured wall traces. The constrained scheme still
    requires numerical qualification (DAE initialization, wall reactions,
    energy budget, convergence); CN with a nonlinear Hamiltonian does not
    imply exact discrete energy conservation.

MINIMUM USER WORKFLOW (with SCRIMP >=1.3.1 numerical environment):
    python sandbox/sloshing_tank.py --mode both --final-time 0.1 \\
        --time-step 0.002 --output-dir outputs/sloshing_tank

Closed-wall research pilot (separate output directory):
    python sandbox/sloshing_tank.py --walls closed --mode solve \\
        --final-time 0.02 --time-step 0.002 \\
        --output-dir outputs/sloshing_tank/closed_pilot

Render later, without GetFEM/SCRIMP (but with numpy/matplotlib/Pillow):
    python sandbox/sloshing_tank.py --mode render \\
        --data outputs/sloshing_tank/sloshing_tank.npz \\
        --output-dir outputs/sloshing_rendered

Fast renderer self-check on any Python with numpy/matplotlib/Pillow:
    python sandbox/sloshing_tank.py --self-test

No ffmpeg subprocess, moviepy, or external video encoder is used.
Only Matplotlib's PillowWriter creates the GIF.
"""

# Future annotations are harmless here, but useful to readers browsing help().
from __future__ import annotations

# argparse is the Python standard-library command-line parser.
import argparse
# csv writes a transparent numerical table alongside the animation.
import csv
# json stores parameters inside the portable NPZ (without pickle).
import json
# math supplies a few elementary constants and input sanity checks.
import math
# tempfile is used only by the self-test, never by a real simulation.
import tempfile
# dataclass names related simulation arrays without a fragile tuple.
from dataclasses import dataclass
# pathlib avoids hard-coded Linux/Windows path separators.
from pathlib import Path
# Type hints are optional; they document expected arguments.
from typing import Any

# NumPy is the only compulsory third-party dependency for the data layer.
import numpy as np

# Constants are the documented *physical* parameters, not display values.
# The width b multiplies depth h to give the section area alpha_h.
TANK_LENGTH = 2.0
TANK_WIDTH = 1.0
# rho is constant; the original derivation assumes it is not x-dependent.
DENSITY = 1.0
# g is gravitational acceleration in the selected system of units.
GRAVITY = 9.81
# nu is the kinematic viscosity of the model.
VISCOSITY = 0.04
# Mt is the mass of the rigid tank, excluding the moving fluid.
TANK_MASS = 5.0
# F_ext(t) = F0 sin(2*pi*t) is the external horizontal force.
FORCE_AMPLITUDE = 0.1
# The forcing frequency is one cycle per unit of physical time.
FORCE_FREQUENCY = 1.0

# Physical endpoints of SCRIMP's built-in Interval mesh (one point per side).
# Keep the boundary region IDs separate from the bulk region Omega=1.
WALL_BOUNDARIES = (("left", "L", 10), ("right", "R", 11))


def add_closed_wall_ports(tank: Any, scrimp_module: Any) -> None:
    """Register two weak Dirichlet ports with wall-reaction multipliers.

    Each flow control U is the prescribed relative boundary velocity;
    its conjugate effort Y is the wall reaction. Use separate boundary
    regions, never a global/lumped replacement for the FE traces.
    """
    for side, suffix, region in WALL_BOUNDARIES:
        name = f"Wall {side}"
        tank.add_control_port(scrimp_module.Control_Port(
            name, f"U_{suffix}", "Prescribed relative wall velocity",
            f"Y_{suffix}", "Wall reaction", "scalar-field",
            region=region, position="flow",
        ))
        tank.add_FEM(scrimp_module.FEM(name, 1, "CG"))


def closed_wall_bricks(scrimp_module: Any) -> list[Any]:
    """Skew trace/reaction pair and algebraic boundary-velocity equation.

    SCRIMP negates bricks in 'flow' position when assembling their
    residuals. The two effort bricks are adjoint with opposite signs.
    Setting U_L=U_R=0 then forces e_u=0 at both endpoints without
    clamping alpha_2=0 (which would be wrong for a moving tank).
    """
    bricks = []
    for side, suffix, region in WALL_BOUNDARIES:
        bricks.extend((
            scrimp_module.Brick(
                f"Wall_flow_{suffix}", f"U_{suffix}*Test_Y_{suffix}",
                [region], position="flow",
            ),
            scrimp_module.Brick(
                f"Wall_reaction_{suffix}", f"Y_{suffix}*Test_alpha_2",
                [region], position="effort",
            ),
            scrimp_module.Brick(
                f"Wall_trace_{suffix}", f"-e_u*Test_Y_{suffix}",
                [region], position="effort",
            ),
        ))
    return bricks



def initialize_closed_rest_state_algebraically(tank: Any) -> dict[str, Any]:
    """Research-only high-index DAE initial projection for THIS rest datum.

    At t=0, q=alpha_2=0, P=D=0, F_ext=0. Prescribe exact algebraic
    co-energies and solve the differentiated wall constraints for the
    reaction multipliers Y_L,Y_R. Never change differential state data.
    This is NOT a generic nonlinear DAE initial-condition projector.
    """
    import getfem as gf

    model = tank.gf_model
    a = real_array(model.variable("alpha_h"), "a0").ravel().copy()
    q = real_array(model.variable("alpha_2"), "q0").ravel().copy()
    p = real_array(model.variable("P"), "P0").ravel()
    d = real_array(model.variable("D"), "D0").ravel()
    if (np.max(np.abs(q)) > 1e-13 or abs(p[0]) > 1e-13
            or abs(d[0]) > 1e-13):
        raise ValueError("algebraic_rest requires q0=P0=D0=0")
    if len(model.variable("e_h")) != len(a) or len(model.variable("e_u")) != len(q):
        raise ValueError("Co-energies must share the CG2/CG1 state spaces")
    model.set_variable("v", np.array([0.]))
    model.set_variable("e_h", DENSITY*GRAVITY/TANK_WIDTH*a)
    model.set_variable("e_u", np.zeros_like(q))
    model.set_variable("e_P", np.array([0.]))
    model.set_variable("e_D", np.array([0.]))

    # Obtain actual GetFEM CG1 DOF positions. No numbering assumption.
    mfq = tank.ports["alpha_2"].get_fem()
    mfa = tank.ports["alpha_h"].get_fem()
    nodes = real_array(mfq.basic_dof_nodes(), "CG1 coordinates").ravel()
    if len(nodes) != len(q):
        raise ValueError("CG1 coordinate mismatch")
    order = np.argsort(nodes)
    x = nodes[order]
    if (len(x) < 3 or np.any(np.diff(x) <= 0)
            or not np.isclose(x[0], 0, atol=1e-12)
            or not np.isclose(x[-1], TANK_LENGTH, atol=1e-12)):
        raise ValueError("Expected distinct CG1 interval nodes")
    mids = (x[1:]+x[:-1])/2
    # Interpolate the actual *projected* initial CG2 section field.
    samples = real_array(
        gf.compute_interpolate_on(mfa, a, np.r_[x, mids][None, :]),
        "initial CG2 section"
    ).ravel()
    endpoint, midpoint = samples[:len(x)], samples[len(x):]

    n=len(x)
    M=np.zeros((n,n))
    f=np.zeros(n)
    m=np.zeros(n)
    gx,gw=np.polynomial.legendre.leggauss(5)
    xi=(gx+1)/2
    shape=np.stack((1-xi,xi),axis=1)
    for k,dx in enumerate(np.diff(x)):
        l,mid,r=endpoint[k],midpoint[k],endpoint[k+1]
        area=(2*xi**2-3*xi+1)*l+(-4*xi**2+4*xi)*mid+(2*xi**2-xi)*r
        area_x=((4*xi-3)*l+(4-8*xi)*mid+(4*xi-1)*r)/dx
        if np.min(area)<=0:
            raise ValueError("Nonpositive initial section")
        weights=.5*dx*gw*area
        M[k:k+2,k:k+2]+=np.einsum("q,qi,qj->ij",weights,shape,shape)
        m[k:k+2]+=np.einsum("q,qi->i",weights,shape)
        f[k:k+2]-=np.einsum(
            "q,qi->i",weights*(DENSITY*GRAVITY/TANK_WIDTH)*area_x,shape
        )

    # Weak q momentum: M qdot = f + B*Y. Differentiate wall velocities
    # u_wall=q_wall/rho-v=0 AND Mt*v+integral(a*q)=P, Pdot(0)=0:
    # qdot_wall/rho + integral(a*qdot)/Mt = 0.
    B=np.zeros((n,2))
    B[0,0]=B[-1,1]=1.
    C=np.tile(m/TANK_MASS,(2,1))
    C[0,0]+=1/DENSITY
    C[1,-1]+=1/DENSITY
    K=np.block([[M,-B],[C,np.zeros((2,2))]])
    rhs=np.r_[f,0.,0.]
    sol=np.linalg.solve(K,rhs)
    qdot_sorted,Y=sol[:n],sol[n:]
    residual=float(np.linalg.norm(K@sol-rhs))
    if not np.isfinite(residual) or residual>1e-9:
        raise ArithmeticError("Algebraic acceleration KKT residual: "+str(residual))
    qdot=np.empty(n)
    qdot[order]=qdot_sorted
    vdot=-float(m@qdot_sorted)/TANK_MASS
    for j,suffix in enumerate(("L","R")):
        for variable,value in ((f"U_{suffix}",0.),(f"Y_{suffix}",Y[j])):
            if len(model.variable(variable))!=1:
                raise ValueError(f"{variable} must have exactly one wall DOF")
            model.set_variable(variable,np.array([value]))
    return dict(
        strategy="algebraic_rest", no_pseudo_time=True,
        wall_reactions=Y.copy(), alpha_2_dot=qdot.copy(),
        tank_acceleration=vdot, kkt_residual_l2=residual,
        wall_acceleration_residual=float(max(
            abs(qdot_sorted[0]/DENSITY-vdot),
            abs(qdot_sorted[-1]/DENSITY-vdot),
        )),
        initial_differential_coefficients={
            name:real_array(model.variable(name),name).copy()
            for name in ("alpha_h","alpha_2","P","D")
        },
    )


@dataclass
class TankSeries:
    """The actual saved PDE/ODE trajectory, converted into portable arrays.

    This is also the serialized schema of `sloshing_tank.npz`.
    Shapes: times=(Nt,), x=(Nx,), depths=(Nt,Nx), all others=(Nt,).
    The GIF reads *only* this structure; it never invents PDE fields.
    """

    # Time instants saved by the real PETSc integration.
    times: np.ndarray
    # Physical abscissae *relative to the tank*, in [0, TANK_LENGTH].
    x: np.ndarray
    # Physical depth h=alpha_h/b at each time and sampling abscissa.
    depths: np.ndarray
    # Tank displacement D, in the coordinates of the model.
    positions: np.ndarray
    # Tank absolute horizontal velocity v.
    velocities: np.ndarray
    # Total fluid + tank energy, with the original absolute-fluid term.
    energies: np.ndarray
    # P_ext(t) = F_ext(t) * v(t).
    input_power: np.ndarray
    # D_visc(t) = integral(rho*nu*alpha_h*(d_x u)^2) dx >= 0.
    viscous_power: np.ndarray
    # Cumulative trapezoidal approximation to integral(P_ext dt).
    input_work: np.ndarray
    # Cumulative trapezoidal approximation to integral(D_visc dt).
    viscous_loss: np.ndarray
    # Measured defect: H-H0-input_work+viscous_loss.
    balance_defect: np.ndarray
    # Total fluid mass (rho*integral(alpha_h) dx).
    fluid_mass: np.ndarray
    # Generalized total momentum P.
    total_momentum: np.ndarray
    # Algebraic constraint error Mt*v + int(alpha_h*alpha_2) - P.
    momentum_constraint: np.ndarray
    # Relative water velocity u evaluated at the left wall.
    left_wall_u: np.ndarray
    # Relative water velocity u evaluated at the right wall.
    right_wall_u: np.ndarray
    # Time scheme name (`cn` or `bdf`) is metadata, not a time series.
    scheme: str = "cn"


def real_array(values: Any, name: str) -> np.ndarray:
    """Reject non-finite or significantly complex values, do not hide them.

    SCRIMP can be built with complex PETSc even for a real-valued PDE.
    Tolerate only representation-level imaginary roundoff here.
    """
    # First preserve the original dtype, so complex numbers stay visible.
    array = np.asarray(values)
    # Complex PETSc vectors can be real up to machine precision.
    if np.iscomplexobj(array):
        # Scale the tolerance by the typical size of the real component.
        scale = max(1.0, float(np.max(np.abs(array.real))))
        # A substantial imaginary part means this is not our real model.
        if np.max(np.abs(array.imag)) > 1e-10 * scale:
            raise ValueError(f"{name} contains non-negligible imaginary values")
        # Remove only verified negligible imaginary roundoff.
        array = array.real
    # Use one portable numeric dtype when writing plots and archives.
    array = np.asarray(array, dtype=float)
    # Never plot NaN/Inf or silently conceal a diverged simulation.
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} contains NaN or Inf")
    # Return an independent array only when NumPy conversion needs one.
    return array


def trapezoidal_cumulative(times: np.ndarray, signal: np.ndarray) -> np.ndarray:
    """Integrate a sampled time signal; report QUADRATURE, not an exact law."""
    # No cumulative work has occurred at the initial instant.
    result = np.zeros(len(times), dtype=float)
    # A single snapshot has no time interval to integrate.
    if len(times) < 2:
        return result
    # Width of each physical time interval (need not be constant).
    dt = np.diff(times)
    # Trapezoidal area between each pair of saved signal samples.
    increments = 0.5 * (signal[:-1] + signal[1:]) * dt
    # Accumulate the signed physical work or nonnegative dissipation.
    result[1:] = np.cumsum(increments)
    return result


def validate_series(data: TankSeries) -> None:
    """Check shape, positivity on sampled points and power identity."""
    # All saved times must be present in their physical order.
    t = real_array(data.times, "times")
    if t.ndim != 1 or len(t) < 2 or not np.all(np.diff(t) > 0):
        raise ValueError("Need at least two strictly increasing saved times")
    # The plotting mesh follows one physical interval from left to right.
    x = real_array(data.x, "x")
    if x.ndim != 1 or len(x) < 3 or not np.all(np.diff(x) > 0):
        raise ValueError("Need at least three increasing positions x")
    # Every FEM height snapshot must supply exactly one value per x.
    if data.depths.shape != (len(t), len(x)):
        raise ValueError("depths must have shape (number of times, number of x)")
    # All other stored physical observables have exactly one value per t.
    scalar_names = (
        "positions", "velocities", "energies", "input_power",
        "viscous_power", "input_work", "viscous_loss",
        "balance_defect", "fluid_mass", "total_momentum",
        "momentum_constraint", "left_wall_u", "right_wall_u",
    )
    for name in scalar_names:
        if np.asarray(getattr(data, name)).shape != t.shape:
            raise ValueError(f"{name} must have one scalar per stored time")
    # Every saved number (including boundary traces) must be finite.
    for name in ("depths", *scalar_names):
        real_array(getattr(data, name), name)
    # A positive sampled depth is necessary; it is NOT a pointwise FE proof.
    if np.min(data.depths) <= 0.0:
        raise ValueError("Non-positive sampled water depth; cannot visualize")
    # Viscosity is dissipative by its quadratic formula (allow roundoff).
    if np.min(data.viscous_power) < -1e-9:
        raise ValueError("Viscous dissipation must not be significantly negative")
    # The defect definition is independently checked, not trusted as metadata.
    expected_defect = (
        data.energies - data.energies[0] - data.input_work + data.viscous_loss
    )
    if not np.allclose(expected_defect, data.balance_defect,
                       rtol=2e-8, atol=1e-9):
        raise ValueError("Inconsistent physical energy/work balance arrays")
    # The time method is recorded, never silently guessed by the renderer.
    if data.scheme not in {"cn", "bdf"}:
        raise ValueError("Unknown PETSc time integration scheme")


def sloshing_tank(
    mesh_size: float = 0.1,
    final_time: float = 0.1,
    plot: bool = False,
    time_step: float = 0.002,
    save_step: float | None = None,
    adaptive: bool = False,
    time_scheme: str = "cn",
    walls: str = "open",
    initialization: str = "pseudo",
):
    """Solve the original-variable 1-D fluid PDE + translating-tank ODE.

    The positional/keyword signature remains compatible with the older
    `sandbox/tank_convergence.py`; one new file is all that users need.
    The returned object is the real SCRIMP DPHS, with diagnostics attached.
    """
    # SCRIMP is imported ONLY by the numerical path, not by `--render`.
    import scrimp as S
    # GetFEM provides the real finite-element interpolation and integrals.
    import getfem as gf

    # Runtime package validation stops someone accidentally using v1.3.0.
    from importlib.metadata import version
    # The new parameter exists in version 1.3.1 and later SCRIMP releases.
    scrimp_version = version("scrimp")
    if tuple(int(x) for x in scrimp_version.split(".")[:3]) < (1, 3, 1):
        raise RuntimeError(f"SCRIMP >=1.3.1 required, got {scrimp_version}")

    # Positive mesh width, time horizon and timestep are non-negotiable.
    if any(not math.isfinite(float(x)) or float(x) <= 0
           for x in (mesh_size, final_time, time_step)):
        raise ValueError("mesh_size, final_time, and time_step must be positive finite")
    # Set default snapshot cadence equal to time step (no interpolation).
    if save_step is None:
        save_step = time_step
    if not math.isfinite(float(save_step)) or save_step <= 0:
        raise ValueError("save_step must be positive finite")
    # The supported methods were already exercised in the old prototype.
    if time_scheme not in ("cn", "bdf"):
        raise ValueError("time_scheme must be 'cn' or 'bdf'")
    if walls not in ("open", "closed"):
        raise ValueError("walls must be 'open' or 'closed'")
    if initialization not in ("pseudo", "algebraic_rest", "algebraic"):
        raise ValueError("initialization must be pseudo, algebraic_rest or algebraic")
    if initialization in ("algebraic", "algebraic_rest") and walls != "closed":
        raise ValueError("Algebraic DAE pilots currently require closed walls")

    # This suppresses GetFEM's Python-level trace verbosity, not C++ logs.
    gf.util_trace_level(0)

    # SCRIMP real-valued DPHS (PETSc itself may use complex scalars).
    tank = S.DPHS("real")
    # Uniform 1-D finite-element interval with physical length ell=2.
    tank.set_domain(S.Domain("Interval", {"L": TANK_LENGTH, "h": mesh_size}))
    # Preserve the physical geometry alongside the model for rendering.
    tank.sloshing_visualization = {"length": TANK_LENGTH, "width": TANK_WIDTH}
    tank.sloshing_wall_mode = walls

    # First fluid state is original alpha_h=b*h: sectional area, NOT height.
    alpha_h = S.State("alpha_h", "Fluid cross-section b h", "scalar-field")
    # Second fluid state is original alpha_2=rho*(u+v), NOT mom=alpha_h*alpha_2.
    alpha_2 = S.State("alpha_2", "Fluid absolute momentum density", "scalar-field")
    # Mechanical momentum P is ONE global scalar, NOT a DG0 field.
    total_p = S.State("P", "Generalized total momentum", "lumped")
    # Mechanical position D is another independent global scalar.
    position = S.State("D", "Tank horizontal position", "lumped")

    # Efforts share the state discretizations (alpha_2 effort is WEIGHTED).
    e_h = S.CoState("e_h", "Area co-energy", alpha_h)
    # e_u=u is the *relative* fluid velocity in the weighted alpha_2 pairing.
    e_u = S.CoState("e_u", "Fluid velocity relative to tank", alpha_2)
    # e_P=v is the tank velocity conjugate to total momentum P.
    e_P = S.CoState("e_P", "Tank velocity", total_p)
    # e_D=0 because the tank has no position-dependent potential here.
    e_D = S.CoState("e_D", "Tank position co-energy", position)

    # Register all four states before building any GetFEM weak bricks.
    for state in (alpha_h, alpha_2, total_p, position):
        tank.add_state(state)
    # Register all four matching co-energy variables.
    for costate in (e_h, e_u, e_P, e_D):
        tank.add_costate(costate)

    # Single scalar algebraic unknown v; `substituted=True` delegates it to
    # SCRIMP's consistent nonlinear DAE handling rather than treating v as FE.
    tank.add_port(S.Port("tank_velocity", "v", "unused", "lumped",
                         algebraic=True, substituted=True))

    # Quadratic CG for fluid section (surface h varies continuously).
    tank.add_FEM(S.FEM("alpha_h", 2, "CG"))
    # Linear CG for alpha_2; co-state e_u shares this FEM space.
    tank.add_FEM(S.FEM("alpha_2", 1, "CG"))
    # Three *global* scalars have exactly one DOF apiece.
    for name in ("P", "D", "tank_velocity"):
        tank.add_lumped_port(name)

    if walls == "closed":
        # These are genuine boundary FE variables, not extra PDE states.
        add_closed_wall_ports(tank, S)

    # GWFL strings use these names; str(float) avoids locale surprises.
    constants = {
        "ell": TANK_LENGTH, "width": TANK_WIDTH,
        "rho": DENSITY, "grav": GRAVITY,
        "nu": VISCOSITY, "Mt": TANK_MASS,
    }
    for name, value in constants.items():
        tank.gf_model.add_macro(name, str(float(value)))
    # Explicit time-dependent mechanical force on the canonical P equation.
    tank.gf_model.add_macro(
        "force", f"{FORCE_AMPLITUDE}*sin({2*math.pi*FORCE_FREQUENCY}*t)"
    )

    # Weak forms are assembled as named SCRIMP bricks. The variable named
    # Test_X is the GetFEM test function corresponding to state/effort X.
    bricks = [
        # (1) Standard mass operator for the section-area time derivative.
        S.Brick("M_alpha_h", "alpha_h*Test_alpha_h", [1],
                dt=True, position="flow"),

        # (2) SELECTIVE NONLINEAR MASS (available since SCRIMP 1.3.1): alpha_h * dt(alpha_2).
        # The primitive alpha_h*alpha_2*Test_alpha_2 depends on BOTH
        # alpha_h and alpha_2. Without the selector, GetFEM would return
        # dt(alpha_h*alpha_2) = alpha_h*dt(alpha_2)+alpha_2*dt(alpha_h).
        # dt_variables restricts ONLY differentiated time columns to
        # alpha_2; all state variations remain present in the Jacobian.
        S.Brick("M_alpha_2", "alpha_h*alpha_2*Test_alpha_2", [1],
                dt=True, linear=False, position="flow",
                dt_variables=("alpha_2",)),

        # (3) P_dot is a global ordinary differential equation.
        # Dividing by ell makes integral(Test_P/ell) == 1, not ell.
        S.Brick("M_P", "P*Test_P/ell", [1], dt=True, position="flow"),
        # (4) D_dot is another global ODE, again normalized by ell.
        S.Brick("M_D", "D*Test_D/ell", [1], dt=True, position="flow"),

        # (5) First off-diagonal skew entry:
        # alpha_h_dot = -d_x(alpha_h*e_u).
        # After integration by parts: +int alpha_h*e_u*d_x(Test_alpha_h).
        # Closed-wall boundary terms are OMITTED (see explicit warning).
        S.Brick("J_h_u", "alpha_h*e_u*Grad(Test_alpha_h)", [1],
                linear=False, position="effort"),

        # (6) Transpose partner, with the alpha_h-weighted alpha_2 mass:
        # alpha_h*alpha_2_dot = -alpha_h*d_x(e_h) + viscosity.
        S.Brick("J_u_h", "-alpha_h*Grad(e_h)*Test_alpha_2", [1],
                linear=False, position="effort"),

        # (7) Viscous part integrated once by parts:
        # -int rho*nu*alpha_h*d_x(u)*d_x(Test_alpha_2).
        # Its continuous dissipation with Test_alpha_2=u is >=0.
        # Boundary viscous traction is OMITTED as an experimental choice.
        S.Brick("R_viscous",
                "-rho*nu*alpha_h*Grad(e_u)*Grad(Test_alpha_2)", [1],
                linear=False, position="effort"),

        # (8) Canonical rigid-body pair: P_dot = -e_D + force.
        S.Brick("J_P_D", "-e_D*Test_P/ell", [1], position="effort"),
        # (9) Canonical rigid-body pair: D_dot = e_P = v.
        S.Brick("J_D_P", "e_P*Test_D/ell", [1], position="effort"),
        # (10) F_ext(t) acts ONLY on total momentum P.
        S.Brick("Applied_force", "force*Test_P/ell", [1],
                linear=False, position="effort"),

        # (11) Constitutive relation e_h = dH/d(alpha_h), holding P fixed.
        # The first brick moves the independent co-energy to the left.
        S.Brick("CR_h_effort", "-e_h*Test_e_h", [1]),
        # The potential energy rho*g*alpha_h^2/(2*b) produces rho*g*h.
        S.Brick("CR_h_grav", "rho*grav*alpha_h/width*Test_e_h", [1]),
        # The original kinetic alpha_2^2/(2*rho) and -v*alpha_2.
        # This is nonlinear because v is coupled through a global integral.
        S.Brick("CR_h_kinetic",
                "(alpha_2*alpha_2/(2*rho)-v*alpha_2)*Test_e_h", [1],
                linear=False),

        # (12) Weighted alpha_2 pairing means e_u = alpha_2/rho - v.
        S.Brick("CR_u_effort", "-e_u*Test_e_u", [1]),
        S.Brick("CR_u_absolute", "alpha_2/rho*Test_e_u", [1]),
        S.Brick("CR_u_tank", "-v*Test_e_u", [1]),

        # (13) Mechanical effort e_P=dH/dP = v, and e_D=dH/dD=0.
        S.Brick("CR_P", "(v-e_P)*Test_e_P/ell", [1]),
        S.Brick("CR_D", "-e_D*Test_e_D/ell", [1]),

        # (14) ONE exact global algebraic relation, not an arbitrary
        # local approximation: integral(alpha_h*alpha_2) + Mt*v -P=0.
        # The (Mt*v-P)/ell part integrates to exactly Mt*v-P.
        S.Brick("Global_velocity_constraint",
                "(alpha_h*alpha_2 + (Mt*v-P)/ell)*Test_v", [1],
                linear=False),
    ]
    if walls == "closed":
        bricks.extend(closed_wall_bricks(S))
    # Register every brick; GetFEM/PETSc handles their true FE assembly.
    for brick in bricks:
        tank.add_brick(brick)
    if walls == "closed":
        # Homogeneous velocity control makes the boundary reaction do no work.
        # set_control also creates the constitutive equation for each U.
        for side, suffix, region in WALL_BOUNDARIES:
            tank.set_control(f"Wall {side}", "0.")

    # Start with a smooth, strictly positive section-area perturbation.
    # The closed-wall mode enforces e_u=0 weakly at both endpoints.
    tank.set_initial_value("alpha_h", "2.0+0.06*np.exp(-12.0*(x-0.8)**2)")
    # Zero absolute alpha_2 with v=0 corresponds to zero relative u.
    tank.set_initial_value("alpha_2", "0.0")
    # Initial total momentum is zero (fluid and tank initially at rest).
    tank.set_initial_value("P", 0.0)
    # Tank origin is at horizontal displacement D(0)=0.
    tank.set_initial_value("D", 0.0)
    # Algebraic guess consistent with P=0 and alpha_2=0 initially.
    tank.gf_model.set_variable("v", np.asarray([0.0]))
    algebraic_report = (
        initialize_closed_rest_state_algebraically(tank)
        if initialization == "algebraic_rest" else None
    )

    # PETSc TS integrates the differential-algebraic coupled system.
    options = dict(
        # Crank--Nicolson by default, BDF2 available for comparison.
        ts_type=time_scheme,
        # Reach the requested endpoint instead of silently stepping past it.
        ts_exact_final_time="matchstep",
        # Robust single-rank sparse direct solve for this pedagogical pilot.
        ksp_type="gmres",
        pc_type="lu",
        pc_factor_mat_solver_type="superlu",
        t_0=0.0,
        t_f=float(final_time),
        dt=float(time_step),
        dt_save=float(save_step),
        # This model has a NONLINEAR mass and an algebraic lumped port.
        # The default v1.3.1 initializer is the linear-only "algebraic"
        # projector, which deliberately rejects this system. The native
        # historical "pseudo" initializer is explicitly selected here;
        # it performs a tiny compatible PETSc TS step and may slightly
        # modify the nominal differential initial coefficients.
        init_step=(initialization!="algebraic_rest"),
    )
    if initialization=="pseudo":
        options.update(
            init_step_ts_type="pseudo", init_step_dt=float(time_step)**2
        )
    elif initialization=="algebraic":
        options["init_step_ts_type"]="algebraic"
    # BDF2 has a formally second-order implicit multistep rule.
    if time_scheme == "bdf":
        options["ts_bdf_order"] = 2
    # An explicitly non-adaptive run supports reproducible dt studies.
    if not adaptive:
        options["ts_adapt_type"] = "none"
    tank.set_time_scheme(**options)

    # Compute actual FEM/ODE states. If PETSc fails, do NOT render fake data.
    tank.solve()
    if initialization == "algebraic":
        report=tank.initialization_report
        if (report is None or report.get("status")!="PASS" or
                not report.get("differential_initial_exact",False)):
            raise AssertionError("Generic algebraic DAE initialization was not accepted")
        print("algebraic generic initial residual: "
              f"{report['native_full_initial_residual_l2']:.9e}; "
              f"hidden constraints: {report['hidden_constraint_count']}",flush=True)
    if algebraic_report is not None:
        initial = real_array(tank.solution["z"][0], "initial full FE state")
        for name,expected in algebraic_report["initial_differential_coefficients"].items():
            i,count=tank.gf_model.interval_of_variable(name)
            if not np.array_equal(initial[i:i+count],expected):
                raise AssertionError(f"Initial state {name} changed")
        tank.sloshing_algebraic_rest_report=algebraic_report
        print(
            f"algebraic_rest KKT residual: {algebraic_report['kkt_residual_l2']:.9e}; "
            f"tank_acceleration: {algebraic_report['tank_acceleration']:.9e}; "
            f"wall_acceleration_residual: "
            f"{algebraic_report['wall_acceleration_residual']:.9e}",
            flush=True,
        )

    # The Hamiltonian terms are evaluated FROM real GetFEM FE solutions.
    tank.hamiltonian.set_name("Physical fluid + translating tank Hamiltonian")
    # Fluid absolute kinetic energy follows alpha_h*alpha_2^2/(2*rho).
    tank.hamiltonian.add_term(S.Term(
        "Fluid absolute kinetic",
        "alpha_h*alpha_2*alpha_2/(2*rho)", [1]))
    # Fluid gravitational energy uses alpha_h=b*h.
    tank.hamiltonian.add_term(S.Term(
        "Fluid gravitational", "rho*grav*alpha_h*alpha_h/(2*width)", [1]))
    # Global tank kinetic energy; 1/ell prevents double counting.
    tank.hamiltonian.add_term(S.Term(
        "Rigid tank kinetic", "Mt*v*v/(2*ell)", [1]))

    # Get real saved times from PETSc, never invent a uniform grid.
    times = real_array(tank.solution["t"], "saved PETSc times").ravel()
    # Exact same physical sampling is used for every integrated observable.
    P = real_array(tank.get_solution("P"), "P(t)").ravel()
    v = real_array(tank.get_solution("v"), "v(t)").ravel()
    D = real_array(tank.get_solution("D"), "D(t)").ravel()
    # The scalar integral is computed by GetFEM, not by summing DOFs.
    fluid_momentum = real_array(tank.get_quantity(
        "alpha_h*alpha_2"), "fluid absolute momentum integral").ravel()
    # Fluid section integral times rho is the actual conserved fluid mass.
    fluid_mass = DENSITY * real_array(tank.get_quantity(
        "alpha_h"), "fluid mass integral").ravel()
    # This residual tests the single true lumped velocity constraint.
    constraint = TANK_MASS * v + fluid_momentum - P
    # External force sampled at exactly the same saved physical instants.
    force = FORCE_AMPLITUDE * np.sin(2*np.pi*FORCE_FREQUENCY*times)
    # The true continuous input power is force times tank velocity.
    input_power = force * v
    # Nonnegative continuum viscous loss calculated on each computed FE field.
    viscous = real_array(tank.get_quantity(
        "rho*nu*alpha_h*(Grad_e_u.Grad_e_u)"),
        "viscous dissipation").ravel()
    # Hamiltonian is evaluated from its declared physical GetFEM terms.
    energy = real_array(tank.get_Hamiltonian(), "Hamiltonian").ravel()
    # The energy accounting defect uses trapezoidal postprocessing ONLY.
    input_work = trapezoidal_cumulative(times, input_power)
    viscous_loss = trapezoidal_cumulative(times, viscous)
    defect = energy - energy[0] - input_work + viscous_loss
    # The exact force impulse is available for this particular sinusoid.
    impulse_exact = FORCE_AMPLITUDE / (2*np.pi*FORCE_FREQUENCY) * (
        1-np.cos(2*np.pi*FORCE_FREQUENCY*times))
    # A valuable independent check of the external momentum balance.
    impulse_error = float(np.max(np.abs(P-P[0]-impulse_exact)))

    # Full wall-trace evaluation is deferred to extract_series below, where
    # the actual reconstructed u(x,t) is also used for the GIF.
    tank.sloshing_power_balance = dict(
        times=times, hamiltonian=energy, input_power=input_power,
        viscous_dissipation_power=viscous, input_work=input_work,
        viscous_loss=viscous_loss, expected_delta_h=input_work-viscous_loss,
        defect=defect, quadrature="trapezoidal", time_scheme=time_scheme,
    )
    # Record physical diagnostics in a transparent dictionary for scripts.
    tank.sloshing_metrics = dict(
        mesh_size=float(mesh_size), requested_final_time=float(final_time),
        last_saved_time=float(times[-1]), time_step=float(time_step),
        time_scheme=time_scheme, adaptive=bool(adaptive),
        initialization=initialization,
        mass_error=float(np.max(np.abs(fluid_mass-fluid_mass[0]))),
        constraint_error=float(np.max(np.abs(constraint))),
        impulse_exact_error=impulse_error,
        energy_balance_error=float(np.max(np.abs(defect))),
        energy_final_change=float(energy[-1]-energy[0]),
    )
    # Preserve the raw coupled state observables for portable extraction.
    tank.sloshing_state_values = dict(
        times=times, P=P, v=v, D=D, fluid_mass=fluid_mass,
        constraint=constraint,
    )

    # Show meaningful conservation statistics at the end of real solving.
    for name in ("mass_error", "constraint_error", "impulse_exact_error",
                 "energy_balance_error"):
        print(f"{name}: {tank.sloshing_metrics[name]:.9e}")
    print(f"time integrator: {time_scheme}; saved: {len(times)}; ")
    if walls == "open":
        print("NOTE: open-wall reference mode; impermeability is NOT imposed.")
    else:
        print("NOTE: closed-wall constraints requested; physical qualification pending.")
    # Plot interactive figures only for code calling this function directly.
    if plot:
        import matplotlib.pyplot as plt
        plt.figure()
        plt.plot(times, energy-energy[0], label="H-H0")
        plt.plot(times, input_work-viscous_loss,
                 label="work minus dissipation")
        plt.plot(times, defect, label="balance defect")
        plt.legend()
        plt.grid(True)
        plt.show()
    # Return the native DPHS (caller may inspect every SCRIMP object).
    return tank


def extract_series(tank: Any, samples: int = 121) -> TankSeries:
    """Interpolate *computed FE snapshots* at real tank-relative positions.

    NEVER replace the FE solution with a drawn sine wave. GetFEM supplies
    one real sampled water column for each actual saved PETSc solution.
    """
    # Only the solve/extraction path imports GetFEM.
    import getfem as gf
    # A curve needs at least 3 samples, including both wall points.
    if samples < 3:
        raise ValueError("--samples must be >=3")
    # The interval is [0,ell] in SCRIMP's Interval Domain.
    x = np.linspace(0.0, TANK_LENGTH, int(samples))
    # GetFEM compute_interpolate_on expects shape (geometric_dim, n_pts).
    points = x.reshape(1, -1)
    # A State's Port retains the GetFEM mesh_fem used in the solve.
    fem_area = tank.ports["alpha_h"].get_fem()
    fem_velocity = tank.ports["alpha_2"].get_fem()
    # Snapshots are original coefficient vectors at each saved time.
    area_snapshots = tank.get_solution("alpha_h")
    alpha2_snapshots = tank.get_solution("alpha_2")
    # Acquire time and lumped-scalar data cached by the solve function.
    state = tank.sloshing_state_values
    times = real_array(state["times"], "t").ravel()
    # Refuse to accidentally combine different or truncated solution grids.
    if len(area_snapshots) != len(times) or len(alpha2_snapshots) != len(times):
        raise RuntimeError("Stored finite-element snapshots and time grid differ")

    # Allocate physical depth and wall-speed arrays for all snapshots.
    depths = np.empty((len(times), len(x)), dtype=float)
    left_u = np.empty(len(times), dtype=float)
    right_u = np.empty(len(times), dtype=float)
    # Algebraic scalar v(t) is a real state variable, not a curve fit.
    velocity = real_array(state["v"], "tank velocity").ravel()
    for k in range(len(times)):
        # Each FE field must be interpolated with its OWN FEM space.
        a_k = real_array(area_snapshots[k], f"alpha_h coefficients {k}").ravel()
        q_k = real_array(alpha2_snapshots[k], f"alpha_2 coefficients {k}").ravel()
        # Reconstruct the computed sectional-area field alpha_h(x).
        area = real_array(gf.compute_interpolate_on(fem_area, a_k, points),
                          f"alpha_h sampled {k}").ravel()
        # Reconstruct original alpha_2, not conservative mom.
        q = real_array(gf.compute_interpolate_on(fem_velocity, q_k, points),
                       f"alpha_2 sampled {k}").ravel()
        # Fail fast if an API/FEM mismatch returned an invalid point count.
        if len(area) != len(x) or len(q) != len(x):
            raise RuntimeError("GetFEM point interpolation returned wrong length")
        # Convert original section alpha_h=b*h to true physical height h.
        depths[k] = area / TANK_WIDTH
        # Relative fluid velocity is the original e_u=q/rho-v.
        u = q/DENSITY - velocity[k]
        # Record actual FE wall traces, independently of whether closed-wall
        # constraints were requested; never replace the traces with zeros.
        left_u[k], right_u[k] = u[0], u[-1]

    # Get energy + work on exactly those same PETSc saved times.
    power = tank.sloshing_power_balance
    if not np.array_equal(real_array(power["times"], "power times"), times):
        raise RuntimeError("Power integration uses a different time grid")
    # Put all samples into one portable, serializable structure.
    data = TankSeries(
        times=times, x=x, depths=depths,
        positions=real_array(state["D"], "D"),
        velocities=velocity,
        energies=real_array(power["hamiltonian"], "H"),
        input_power=real_array(power["input_power"], "Pext"),
        viscous_power=real_array(power["viscous_dissipation_power"], "Dvisc"),
        input_work=real_array(power["input_work"], "Wext"),
        viscous_loss=real_array(power["viscous_loss"], "Dvisc_integral"),
        balance_defect=real_array(power["defect"], "energy defect"),
        fluid_mass=real_array(state["fluid_mass"], "fluid mass"),
        total_momentum=real_array(state["P"], "P"),
        momentum_constraint=real_array(state["constraint"], "constraint"),
        left_wall_u=left_u, right_wall_u=right_u,
        scheme=str(power["time_scheme"]),
    )
    # Validate everything before writing user-facing physical evidence.
    validate_series(data)
    # Emit wall-trace warnings even when other diagnostics look excellent.
    wall_max = float(max(np.max(np.abs(left_u)), np.max(np.abs(right_u))))
    tank.sloshing_metrics["wall_velocity_max"] = wall_max
    print(f"max |relative velocity at either wall|: {wall_max:.9e}")
    if getattr(tank, "sloshing_wall_mode", "open") == "closed":
        if wall_max > 1e-8:
            print("WARNING: imposed closed-wall FE traces exceed 1e-8; investigate the constraint.")
        else:
            print("Closed-wall FE trace check <= 1e-8 (full physical qualification still pending).")
    elif wall_max > 1e-5:
        print("WARNING: e_u at tank walls is nonzero; this is the unconstrained reference.")
    return data


# NPZ is NumPy's documented compressed archive format, without video codecs.
NPZ_FIELDS = (
    "times", "x", "depths", "positions", "velocities", "energies",
    "input_power", "viscous_power", "input_work", "viscous_loss",
    "balance_defect", "fluid_mass", "total_momentum",
    "momentum_constraint", "left_wall_u", "right_wall_u",
)


def save_npz(data: TankSeries, destination: Path) -> None:
    """Save all real FE-derived plotting data, no insecure object pickle."""
    # Validate power identities and data shape at the serialization boundary.
    validate_series(data)
    # Use a plain string scalar as schema metadata (allow_pickle=False safe).
    content = {name: np.asarray(getattr(data, name)) for name in NPZ_FIELDS}
    # The method is needed when discussing temporal truncation error.
    content["scheme"] = np.asarray(data.scheme)
    # Physically meaningful constants travel with the data.
    content["physical_parameters_json"] = np.asarray(json.dumps({
        "length": TANK_LENGTH, "width": TANK_WIDTH,
        "density": DENSITY, "gravity": GRAVITY,
        "viscosity": VISCOSITY, "tank_mass": TANK_MASS,
        "force_amplitude": FORCE_AMPLITUDE,
        "force_frequency": FORCE_FREQUENCY,
    }, sort_keys=True))
    # np.savez_compressed creates a portable ZIP-based numeric archive.
    np.savez_compressed(destination, **content)


def load_npz(source: Path) -> TankSeries:
    """Render old native numerical data without importing SCRIMP/GetFEM."""
    # Check that the input file really exists before any plotting begins.
    if not source.is_file():
        raise FileNotFoundError(source)
    # Never allow untrusted object loading from an NPZ.
    with np.load(source, allow_pickle=False) as archive:
        # Construct each field explicitly (no deserializing arbitrary objects).
        fields = {name: real_array(archive[name], name) for name in NPZ_FIELDS}
        # The serialized scheme is one of two known strings.
        scheme = str(archive["scheme"].item())
    # Store values under the same schema the live solver produces.
    data = TankSeries(**fields, scheme=scheme)
    # Recheck basic physics and numerics after the file read.
    validate_series(data)
    return data


def save_csv(data: TankSeries, destination: Path) -> None:
    """Write *unscaled* physical diagnostics at actual saved PETSc times."""
    # CSV can be read by Python, LibreOffice or a research analysis script.
    names = ("time", "hamiltonian", "external_power", "viscous_power",
             "integrated_work", "integrated_viscous_loss", "balance_defect",
             "mass", "total_momentum", "constraint_residual",
             "left_wall_u", "right_wall_u", "time_scheme")
    # newline='' is important on Windows (avoids blank lines).
    with destination.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=names)
        writer.writeheader()
        # Every row is an *actual saved time*, not a GIF frame interpolation.
        for k, time in enumerate(data.times):
            writer.writerow({
                "time": float(time),
                "hamiltonian": float(data.energies[k]),
                "external_power": float(data.input_power[k]),
                "viscous_power": float(data.viscous_power[k]),
                "integrated_work": float(data.input_work[k]),
                "integrated_viscous_loss": float(data.viscous_loss[k]),
                "balance_defect": float(data.balance_defect[k]),
                "mass": float(data.fluid_mass[k]),
                "total_momentum": float(data.total_momentum[k]),
                "constraint_residual": float(data.momentum_constraint[k]),
                "left_wall_u": float(data.left_wall_u[k]),
                "right_wall_u": float(data.right_wall_u[k]),
                "time_scheme": data.scheme,
            })


def save_hamiltonian_png(data: TankSeries, destination: Path, dpi: int = 140) -> None:
    """Plot real H, work and dissipation; no synthetic energy curves."""
    # Set a headless raster backend before importing pyplot on the CI runner.
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    # A dedicated PNG is better for reading exact axes and long legends.
    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
    # Gravitational energy makes H itself large; subtract H(0) for clarity.
    axes[0].plot(data.times, data.energies-data.energies[0], label="H(t)-H(0)")
    # The nominal power-budget prediction uses saved trapezoidal samples.
    axes[0].plot(data.times, data.input_work-data.viscous_loss,
                 "--", label="Work - viscous loss")
    axes[0].set_ylabel("Energy change (model units)")
    axes[0].legend()
    axes[0].grid(True, alpha=0.25)
    # The numerical defect has its own vertical scale, so stays visible.
    axes[1].plot(data.times, data.balance_defect, label="Measured defect")
    axes[1].axhline(0, color="black", linewidth=0.75)
    axes[1].set_xlabel("Physical time")
    axes[1].set_ylabel("H-H0-W+D")
    axes[1].grid(True, alpha=0.25)
    # Include the diagnostic limitation *inside* the figure footer.
    fig.suptitle("Translating tank: experimental energy accounting")
    fig.text(0.5, 0.008, "Trapezoidal power quadrature; wall traces not enforced",
             ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(destination, dpi=dpi)
    plt.close(fig)


def interp_snapshot(data: TankSeries, physical_time: float):
    """Linear time interpolation of *saved data* solely for GIF display."""
    # Never extrapolate outside the physical calculation interval.
    t = float(np.clip(physical_time, data.times[0], data.times[-1]))
    # Search for first stored sample not smaller than target time.
    k = int(np.searchsorted(data.times, t, side="right"))
    # Clamp to a valid pair, even for the first/last frame.
    right = min(max(k, 1), len(data.times)-1)
    left = right - 1
    # Fraction of physical time elapsed within the saved interval.
    a = (t-data.times[left]) / (data.times[right]-data.times[left])
    # Display interpolation ONLY: PDE values were solved at saved times.
    depth = (1-a)*data.depths[left] + a*data.depths[right]
    D = (1-a)*data.positions[left] + a*data.positions[right]
    v = (1-a)*data.velocities[left] + a*data.velocities[right]
    H = (1-a)*data.energies[left] + a*data.energies[right]
    return depth, float(D), float(v), float(H)


def save_gif(data: TankSeries, destination: Path, *, fps: int = 10,
             seconds: float = 8.0, dpi: int = 90, surface_scale: float = 3.0,
             motion_scale: float = 1.0) -> None:
    """Draw a GIF with PillowWriter (NO ffmpeg/MP4/subprocess)."""
    # Avoid loading any GUI toolkit in a headless native Docker image.
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    # The Pillow writer is provided by Matplotlib's installed Pillow library.
    from matplotlib.animation import FuncAnimation, PillowWriter

    # Video parameters are presentation-only; never change physical data.
    if fps < 1 or not math.isfinite(seconds) or seconds <= 0 or dpi < 30:
        raise ValueError("GIF fps/seconds/dpi are outside valid ranges")
    if surface_scale <= 0 or motion_scale <= 0:
        raise ValueError("GIF display magnifications must be positive")
    # One frame per visual time, including the exact initial and final time.
    frame_count = max(2, int(round(fps*seconds)))
    frame_times = np.linspace(data.times[0], data.times[-1], frame_count)

    # Real free-surface shape is drawn around the physical mean waterline.
    reference_h = float(np.mean(data.depths[0]))
    # This magnifies deviations, NOT the mean depth or energy diagnostic.
    physical_deviations = data.depths - reference_h
    displayed_h = reference_h + surface_scale * physical_deviations
    # Fixed x range eliminates arbitrary moving axes between frames.
    physical_shift = motion_scale*data.positions
    left = float(np.min(physical_shift)) - 0.15*TANK_LENGTH
    right = float(np.max(physical_shift)) + 1.15*TANK_LENGTH
    # Fixed y range shows all visualized depths and both tank walls.
    ymin = min(0.0, float(np.min(displayed_h)))-0.07*reference_h
    ymax = float(np.max(displayed_h))+0.12*reference_h
    # 4 stacked panels: tank, velocity, energy accounting, energy defect.
    fig, axes = plt.subplots(4, 1, figsize=(10, 8.6),
                             gridspec_kw={"height_ratios": [2.4, 0.85, 0.85, 0.85]})
    tank_ax, vel_ax, energy_ax, defect_ax = axes
    # Main world coordinates include the tank's physical translation.
    tank_ax.set_xlim(left, right)
    tank_ax.set_ylim(ymin, ymax)
    tank_ax.set_ylabel("Height (scaled deviations)")
    tank_ax.set_title("One-file SCRIMP translating-tank research")
    tank_ax.grid(True, alpha=0.16)
    # Draw time-resolved signals in raw, **unamplified** physical units.
    vel_ax.plot(data.times, data.velocities, linewidth=1.5, label="tank velocity v")
    vel_ax.legend(loc="upper right", fontsize=8)
    vel_ax.set_ylabel("v")
    energy_ax.plot(data.times, data.energies-data.energies[0], label="H-H0")
    energy_ax.plot(data.times, data.input_work-data.viscous_loss, "--",
                   label="Work - viscous loss")
    energy_ax.legend(loc="upper right", fontsize=8)
    energy_ax.set_ylabel("Energy")
    defect_ax.plot(data.times, data.balance_defect, label="Measured defect")
    defect_ax.axhline(0, color="black", linewidth=0.75)
    defect_ax.set_ylabel("H-H0-W+D")
    defect_ax.set_xlabel("Physical time")
    # Keep identical physical time limits on all three diagnostic panels.
    marker_lines = []
    for ax in (vel_ax, energy_ax, defect_ax):
        ax.set_xlim(data.times[0], data.times[-1])
        ax.grid(True, alpha=0.22)
        # A moving vertical line marks the displayed simulation instant.
        marker_lines.append(ax.axvline(data.times[0], color="tab:red", alpha=0.8))
    # Explicitly mention graphical amplification in a persistent footer.
    fig.text(0.5, 0.01,
             f"Display only: height deviations x{surface_scale:g}, "
             f"translation x{motion_scale:g}; power curves unscaled. "
             "Wall impermeability not yet verified.",
             ha="center", fontsize=8)
    # Native data are sampled at Nt points, but the GIF has its own clock.
    artists = {"water": None, "walls": [], "time_label": None}

    def draw_frame(i: int):
        """Refresh only the diagram; never re-solve or alter the saved data."""
        # Look up the physical time of this visual frame.
        t = float(frame_times[i])
        # Linearly interpolate genuine saved FE data at this display time.
        depth, D, v, H = interp_snapshot(data, t)
        # Translate the rigid tank body, while depth variations are magnified.
        world_x = data.x + motion_scale*D
        display_depth = reference_h + surface_scale*(depth-reference_h)
        # Remove old water polygons, not the axes or the diagnostic lines.
        if artists["water"] is not None:
            artists["water"].remove()
        # Water surface is physical sampled height, modulo stated scaling.
        artists["water"] = tank_ax.fill_between(
            world_x, 0.0, display_depth, color="tab:cyan", alpha=0.7)
        # Remove the old vertical tank-wall lines before drawing the new.
        for line in artists["walls"]:
            line.remove()
        artists["walls"] = [
            tank_ax.plot([world_x[0], world_x[0]], [0, display_depth[0]],
                         color="black", linewidth=3)[0],
            tank_ax.plot([world_x[-1], world_x[-1]], [0, display_depth[-1]],
                         color="black", linewidth=3)[0],
            tank_ax.plot([world_x[0], world_x[-1]], [0, 0],
                         color="black", linewidth=3)[0],
        ]
        # Update the text in the water panel to state the true model values.
        if artists["time_label"] is not None:
            artists["time_label"].remove()
        artists["time_label"] = tank_ax.text(
            0.02, 0.96, f"t={t:.3f} | D={D:.4g} | v={v:.4g} | "
                        f"H-H0={H-data.energies[0]:+.3e} | {data.scheme.upper()}",
            transform=tank_ax.transAxes, ha="left", va="top", fontsize=9)
        # Move diagnostic time cursors to exactly this physical time.
        for line in marker_lines:
            line.set_xdata([t, t])
        return [artists["water"], artists["time_label"],
                *artists["walls"], *marker_lines]

    # Space remains for the footer and all axis titles at GIF resolution.
    fig.tight_layout(rect=(0, 0.035, 1, 0.98))
    # IMPORTANT: PillowWriter writes GIF directly, never invokes ffmpeg.
    animation = FuncAnimation(fig, draw_frame, frames=frame_count,
                              interval=1000/fps, blit=False, repeat=True)
    try:
        # This is deliberately the only animation writer used in the file.
        animation.save(str(destination), writer=PillowWriter(fps=fps), dpi=dpi)
    finally:
        # Do not leak Matplotlib figure state or extra interactive windows.
        plt.close(fig)


def synthetic_self_test() -> None:
    """Offline test of GIF/NPZ/CSV and energy accounting without SCRIMP.

    Synthetic arrays are used *only* in this explicit renderer unit test;
    their provenance is never represented as a native numerical run.
    """
    # Temporary test paths are automatically removed on successful exit.
    with tempfile.TemporaryDirectory(prefix="sloshing-selftest-") as temp:
        root = Path(temp)
        # Three values are enough to test interpolation and end frames.
        t = np.asarray([0.0, 0.5, 1.0])
        x = np.linspace(0.0, TANK_LENGTH, 9)
        # Positive synthetic heights for the *renderer only*.
        heights = np.stack([np.full(len(x), h) for h in (2.0, 2.01, 2.0)])
        # An exactly consistent synthetic work/energy balance.
        work = np.asarray([0.0, 0.01, 0.02])
        diss = np.asarray([0.0, 0.003, 0.007])
        energy = 40.0 + work - diss
        data = TankSeries(
            times=t, x=x, depths=heights,
            positions=np.asarray([0.0, 0.01, 0.02]),
            velocities=np.asarray([0.0, 0.02, 0.0]),
            energies=energy, input_power=np.full(3, 0.02),
            viscous_power=np.full(3, 0.007), input_work=work,
            viscous_loss=diss, balance_defect=np.zeros(3),
            fluid_mass=np.full(3, 4.0), total_momentum=np.zeros(3),
            momentum_constraint=np.zeros(3), left_wall_u=np.zeros(3),
            right_wall_u=np.zeros(3), scheme="cn",
        )
        # Validate algebraic shape and synthetic power identity.
        validate_series(data)
        # Physical rendering at a midpoint must linearly interpolate states.
        depth, pos, vel, _ = interp_snapshot(data, 0.25)
        assert np.allclose(depth, 2.005)
        assert np.isclose(pos, 0.005) and np.isclose(vel, 0.01)
        # Round-trip all arrays through a non-pickled portable archive.
        save_npz(data, root/"tank.npz")
        loaded = load_npz(root/"tank.npz")
        assert np.allclose(loaded.energies, energy)
        # A human-readable CSV must contain exactly three time rows.
        save_csv(loaded, root/"tank.balance.csv")
        with (root/"tank.balance.csv").open(encoding="utf-8") as stream:
            assert len(list(csv.DictReader(stream))) == 3
        # Draw a real PNG and a real GIF using only Pillow.
        save_hamiltonian_png(loaded, root/"tank.png", dpi=55)
        save_gif(loaded, root/"tank.gif", fps=2, seconds=1, dpi=45)
        # Check actual image magic bytes, not just file existence.
        assert (root/"tank.png").read_bytes().startswith(b"\x89PNG")
        assert (root/"tank.gif").read_bytes().startswith((b"GIF87a", b"GIF89a"))
        assert (root/"tank.gif").stat().st_size > 1000
        # Broken energy data must not be silently accepted by renderer.
        loaded.balance_defect[-1] += 1.0
        try:
            validate_series(loaded)
        except ValueError as exc:
            assert "energy" in str(exc)
        else:
            raise AssertionError("Invalid energy accounting was not rejected")
    print("PASS_SLOSHING_ONE_FILE_GIF_NPZ_CSV_SELF_TEST")


def main(argv: list[str] | None = None) -> None:
    """Orchestrate the real simulation or a solver-independent GIF re-render."""
    # All help text lives in this single Python file for portability.
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawTextHelpFormatter)
    # Use --self-test for fast offline proof that ffmpeg is unnecessary.
    parser.add_argument("--self-test", action="store_true",
                        help="Check GIF, CSV, NPZ and energy identities with synthetic test data")
    # `both` is the friendly default: one command runs and visualizes.
    parser.add_argument("--mode", choices=("both", "solve", "render"),
                        default="both", help="Solve, render, or do both")
    # Optional data source for `--mode render` without GetFEM/SCRIMP.
    parser.add_argument("--data", type=Path, default=None,
                        help="Saved NPZ file to render (render mode)")
    # Every generated artifact is placed in this host-visible directory.
    parser.add_argument("--output-dir", type=Path,
                        default=Path("outputs/sloshing_tank"))
    # Original physical FEM mesh resolution (not GIF sampling).
    parser.add_argument("--mesh-size", type=float, default=0.1)
    # Final PETSc simulation time, independent of GIF playback seconds.
    parser.add_argument("--final-time", type=float, default=0.1)
    # Requested PETSc time step (do not confuse with 1/fps).
    parser.add_argument("--time-step", type=float, default=0.002)
    # Physical snapshot interval, not display-frame interval.
    parser.add_argument("--save-step", type=float, default=None)
    # CN is the historical default; BDF2 is optional for comparisons.
    parser.add_argument("--scheme", choices=("cn", "bdf"), default="cn")
    parser.add_argument(
        "--walls", choices=("open", "closed"), default="open",
        help="Open (historical unconstrained) or closed (zero relative wall velocity)",
    )
    # Explicit opt-in adaptation; default is reproducible fixed time steps.
    parser.add_argument(
        "--initialization", choices=("pseudo","algebraic_rest","algebraic"),
        default="pseudo",
        help="Default pseudo time step or research-only exact-rest algebraic DAE",
    )
    parser.add_argument("--adaptive", action="store_true")
    # Number of tank-relative GetFEM interpolation samples per snapshot.
    parser.add_argument("--samples", type=int, default=121)
    # GIF frames per playback second (Pillow, not ffmpeg).
    parser.add_argument("--fps", type=int, default=10)
    # Total playback duration of GIF; physical final_time is independent.
    parser.add_argument("--seconds", type=float, default=8.0)
    # Raster figure resolution; modest values keep GIF sizes reasonable.
    parser.add_argument("--dpi", type=int, default=90)
    # Visual surface-height deviation multiplier: no physical changes.
    parser.add_argument("--surface-scale", type=float, default=3.0)
    # Visual rigid displacement multiplier: no physical changes.
    parser.add_argument("--motion-scale", type=float, default=1.0)
    # Deliberate user approval is needed before overwriting old outputs.
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)

    # The self-test does NOT import SCRIMP/GetFEM or run a fake PDE solve.
    if args.self_test:
        synthetic_self_test()
        return
    # Forbid a confusing --data argument when a real simulation is requested.
    if args.mode != "render" and args.data is not None:
        parser.error("--data is allowed only with --mode render")
    # Rendering can use an NPZ path chosen by the user or this default.
    npz_source = args.data or args.output_dir/"sloshing_tank.npz"
    # The physical solver always runs before opening NPZ output files.
    if args.mode in {"both", "solve"}:
        # A new run must not destroy earlier numerical research evidence.
        planned = (args.output_dir/"sloshing_tank.npz",
                   args.output_dir/"sloshing_tank.balance.csv")
        if not args.overwrite and any(path.exists() for path in planned):
            parser.error("Refusing to overwrite previous numeric outputs; use --overwrite")
        # Solve the native GetFEM/PETSc model in this same file.
        tank = sloshing_tank(mesh_size=args.mesh_size,
                             final_time=args.final_time,
                             time_step=args.time_step, save_step=args.save_step,
                             adaptive=args.adaptive, time_scheme=args.scheme,
                             walls=args.walls,
                             initialization=args.initialization)
        # Interpolate real FE snapshots, including the wall velocity traces.
        data = extract_series(tank, samples=args.samples)
        args.output_dir.mkdir(parents=True, exist_ok=True)
        # Write portable arrays and genuinely physical CSV diagnostics.
        save_npz(data, planned[0])
        save_csv(data, planned[1])
        # Retain exact user inputs and computed error metrics in plain JSON.
        metadata = {"scrimp_minimum": "1.3.1", "state": "alpha_h, alpha_2, P, D",
                    "mesh_size": args.mesh_size, "time_step": args.time_step,
                    "save_step": args.save_step or args.time_step,
                    "final_time": args.final_time, "adaptive": args.adaptive,
                    "scheme": args.scheme, "walls": args.walls,
                    "boundary_status": (
                        "homogeneous relative-wall constraints imposed; unqualified"
                        if args.walls == "closed"
                        else "not independently enforced/qualified"
                    ),
                    **tank.sloshing_metrics}
        (args.output_dir/"sloshing_tank.metrics.json").write_text(
            json.dumps(metadata, indent=2, sort_keys=True)+"\n", encoding="utf-8")
        print(f"Real numerical outputs saved in {args.output_dir.resolve()}")
    else:
        # Pure re-render: NumPy reads stored outputs, no SCRIMP import.
        data = load_npz(npz_source)
        print(f"Rendering saved native FE trajectory from {npz_source.resolve()}")

    # Re-render mode and solve+render mode both create the same figure files.
    if args.mode in {"both", "render"}:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        png_path = args.output_dir/"sloshing_tank_hamiltonian.png"
        gif_path = args.output_dir/"sloshing_tank.gif"
        # Rerendering cannot accidentally overwrite old visual evidence.
        if not args.overwrite and any(path.exists() for path in (png_path, gif_path)):
            parser.error("Refusing to overwrite prior images; use --overwrite")
        # First save a static energy figure useful for scientific reading.
        save_hamiltonian_png(data, png_path, dpi=args.dpi+20)
        # Then create the true animated GIF with PillowWriter.
        save_gif(data, gif_path, fps=args.fps, seconds=args.seconds,
                 dpi=args.dpi, surface_scale=args.surface_scale,
                 motion_scale=args.motion_scale)
        print(f"GIF: {gif_path.resolve()}")
        print(f"Hamiltonian PNG: {png_path.resolve()}")


# This conditional makes importing functions from this file side-effect free.
if __name__ == "__main__":
    # Only command-line execution runs the physical solve or self-test.
    main()
