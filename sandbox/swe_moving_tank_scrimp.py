#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""1-D shallow-water fluid coupled to a translating and yawing rigid tank.

A self-contained SCRIMP/GetFEM/PETSc research driver for the *fluid + tank*
subsystem. There is NO Euler--Bernoulli beam or beam discretization here.
The current research scope is restricted to this subsystem.

Geometry and model
------------------
The tank translates by D(t) along laboratory X and rotates through theta(t)
about the vertical Z axis. The tank-fixed coordinate xi lies in
[-length/2,length/2]. The fluid variables are depth h(xi,t) and longitudinal
velocity u(xi,t) relative to the tank. The narrow-width, hydrostatic 1-D
approximation does NOT resolve transverse fluid motion or wall stresses.

    h_t + (h*u)_xi = 0
    u_t + (u**2/2 + g*h)_xi
        = (4*nu/h)*(h*u_xi)_xi - D_ddot*cos(theta) + xi*omega**2

The centrifugal term xi*omega**2 is essential: for a fixed tank centre and
constant omega, the equilibrium surface is a parabola. The coupled rigid
motion is unknown, not imposed. Its canonical total momenta are P, Ptheta,
with height-dependent inertia; V=D_dot and omega=theta_dot are algebraic.

States and weak-form conventions
--------------------------------
    alpha_h = width*h
    alpha_u = rho*(u + V*cos(theta))   # longitudinal absolute velocity scale
    P, D, Ptheta, theta                # canonical lumped states

The equivalent weighted weak representation uses effort e_u=u and mass
alpha_h*d_t(alpha_u), NOT d_t(alpha_h*alpha_u). Physical closed walls impose
u=0 through weak Lagrange-multiplier constraints, not alpha_u=0.

The two viscosity implementations have the same direct/port physics:
  direct: -4*rho*nu*alpha_h*Grad(e_u)*Grad(Test_alpha_u)
  PFEM:   f_r=Grad(e_u), e_r=4*rho*nu*alpha_h*f_r, with a DG1 port.
The PFEM power pairing is dissipative. No second normal viscous wall-flux
brick is inserted; wall multipliers are NOT a complete physical shell force.

Usage inside the SCRIMP research Docker (from /work)
----------------------------------------------------
  python sandbox/swe_moving_tank_scrimp.py --self-test

  python sandbox/swe_moving_tank_scrimp.py --compare-pfem --wall-audit \
      --no-gifs --scheme bdf --mesh-size 0.1 --degree-h 2 --degree-u 2 \
      --quadrature-order 9 --nu 0.001 --dt 0.002 --final-time 0.04 \
      --output-dir sandbox/outputs/swe_moving_tank/native_reference

  python sandbox/swe_moving_tank_scrimp.py --time-study --scheme bdf \
      --dt 0.002 --final-time 0.04 \
      --output-dir sandbox/outputs/swe_moving_tank/three_time_steps

  python sandbox/swe_moving_tank_scrimp.py --analyze-time-study \
      --output-dir sandbox/outputs/swe_moving_tank/three_time_steps

  python sandbox/swe_moving_tank_scrimp.py --analyze-mechanical-exchange \
      --output-dir sandbox/outputs/swe_moving_tank/three_time_steps

The native solver writes FE state fields, CSV/JSON diagnostics, PNGs, optional
GIFs and a navigable HTML report of actual accepted PETSc states. Both the
viscosity parity tests and the exactly representable weak tests phi=1 and
phi=xi have passed the native 20-step serial BDF reference (8 Dec 2026).
The three-level time study has passed in the same research configuration.
These are case-specific numerical checks, not a proof of general equivalence.

Critical interpretation limits
------------------------------
* Saved-state BE/BDF2 derivatives are reconstructions, NOT measured PETSc
  internal TS-stage/startup derivatives. The first step is reported separately.
* The energy ledger integrates accepted-state power with trapezoidal time
  quadrature. Its observed near-quadratic decay is NOT an exact discrete
  Hamiltonian identity or a proven full-state convergence order.
* Hydrostatic, viscous and multiplier wall contributions are exported
  separately. A complete physical load on the wetted tank shell has NOT
  been independently reconstructed from this reduced 1-D fluid model.
* The aircraft preset is an exploratory parameter proposal, NOT a validated
  aircraft/fuel simulation. The optional legacy --weak-eh-audit is the only
  research path that imports the separate tank_weak_eh.py helper.

The technical baseline, source SHA-256, native results and regression gates
are documented in sandbox/README_swe_moving_tank.md and
sandbox/SWE_MOVING_TANK_P1_AUDIT.md. No SCRIMP library edits are required.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import traceback
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np


# ---------------------------------------------------------------
# 1. Physical parameters: one small, readable configuration block
# ---------------------------------------------------------------
@dataclass(frozen=True)
class Physics:
    length: float = 2.0        # Tank length [m]
    width: float = 1.0         # Tank width [m]
    rho: float = 1000.0         # Liquid density [kg/m^3]
    gravity: float = 9.81      # Vertical gravity [m/s^2]
    nu: float = 1.0e-3         # Kinematic viscosity [m^2/s]
    tank_mass: float = 5.0   # Mass of EMPTY rigid tank [kg]
    tank_inertia: float = 0.8  # Empty tank inertia about vertical axis [kg m^2]
    mean_depth: float = 1.5    # Mean initial water depth [m]
    bump_height: float = 0.04  # Additional smooth local perturbation [m]
    initial_spin: float = 0.20 # Initial tank angular velocity [rad/s]
    force_amplitude: float = 0.0   # Applied laboratory-X force [N]
    torque_amplitude: float = 0.0  # Applied vertical torque [N m]

    def validate(self) -> None:
        positive = (
            self.length, self.width, self.rho, self.gravity,
            self.tank_mass, self.tank_inertia, self.mean_depth,
        )
        if not all(np.isfinite(v) and v > 0 for v in positive):
            raise ValueError("Lengths, mass, inertia, gravity and depth must be positive")
        if not np.isfinite(self.nu) or self.nu < 0:
            raise ValueError("Viscosity must be nonnegative")
        if not all(np.isfinite(v) for v in (
                self.bump_height, self.initial_spin,
                self.force_amplitude, self.torque_amplitude)):
            raise ValueError("All parameters must be finite")
        if self.mean_depth + min(0.0, self.bump_height) <= 0:
            raise ValueError("Initial depth is not positive")


# ---------------------------------------------------------------
# 2. Independent NumPy version of the mechanical formulas
#    These functions work WITHOUT SCRIMP or PETSc, making reviews easy.
# ---------------------------------------------------------------
def integrate(x: np.ndarray, values: np.ndarray) -> float:
    """Integrate a genuine field on its stated spatial coordinate."""
    return float(np.trapezoid(values, x))


def physical_section(xi: np.ndarray, cfg: Physics, equilibrium: bool) -> np.ndarray:
    """Depth at t=0; either a wave or the exact centrifugal parabola.

    For a symmetric interval [-L/2,L/2], average(xi**2)=L**2/12.
    Thus adding (omega^2/(2g))*(xi**2-L**2/12) preserves mean depth.
    """
    if equilibrium:
        return cfg.mean_depth + cfg.initial_spin**2 / (2 * cfg.gravity) * (
            xi**2 - cfg.length**2 / 12
        )
    return cfg.mean_depth + cfg.bump_height * np.exp(
        -12.0 * (xi + 0.13 * cfg.length)**2
    )


def initial_global_momenta(xi: np.ndarray, cfg: Physics, h0: np.ndarray) -> tuple[float, float]:
    """Zero centre speed, rotating water with ZERO relative velocity.

    Initially theta=0 and alpha_u=0, so P=0. The water still carries
    angular momentum: Ptheta=(Jtank + rho*int(width*h*xi**2))*omega.
    """
    inertia_water = integrate(xi, cfg.rho * cfg.width * h0 * xi**2)
    return 0.0, (cfg.tank_inertia + inertia_water) * cfg.initial_spin


def full_energy_and_efforts(
    xi: np.ndarray,
    area: np.ndarray,
    alpha_u: np.ndarray,
    total_p: float,
    total_ptheta: float,
    theta: float,
    cfg: Physics,
) -> dict[str, Any]:
    """Evaluate the exact reduced Hamiltonian and its six derivatives.

    The height-dependent inertia matrix is symmetric and positive:

      [B C] [V]     [P - A]
      [C I] [w]  =  [Ptheta]

      A = cos(theta) * int(area*alpha_u)
      B = Mt + rho*sin(theta)^2 * int(area)
      C = -rho*sin(theta) * int(xi*area)
      I = Jt + rho*int(xi^2*area)

    Never freeze B,C,I: their dependence on the water height creates
    essential inertial forces and keeps the coupling reciprocal.
    """
    xi = np.asarray(xi, dtype=float)
    area = np.asarray(area, dtype=float)
    alpha_u = np.asarray(alpha_u, dtype=float)
    if xi.ndim != 1 or xi.size < 3 or xi.shape != area.shape or xi.shape != alpha_u.shape:
        raise ValueError("Inconsistent 1-D arrays")
    if np.any(np.diff(xi) <= 0) or np.any(area <= 0):
        raise ValueError("Positive section and increasing coordinates required")

    c, s = np.cos(theta), np.sin(theta)
    a0 = integrate(xi, area)
    a1 = integrate(xi, xi * area)
    a2 = integrate(xi, xi * xi * area)
    A = c * integrate(xi, area * alpha_u)
    B = cfg.tank_mass + cfg.rho * s * s * a0
    C = -cfg.rho * s * a1
    I = cfg.tank_inertia + cfg.rho * a2
    mass_matrix = np.array([[B, C], [C, I]])
    if np.linalg.eigvalsh(mass_matrix).min() <= 0:
        raise ValueError("Mechanical inertia is not positive definite")

    V, omega = np.linalg.solve(mass_matrix,
                               np.array([total_p - A, total_ptheta]))
    relative_u = alpha_u / cfg.rho - V * c
    lateral_absolute_velocity = -V * s + xi * omega

    # The potential energy is purely vertical gravity; the tank floor
    # remains horizontal even though the body spins in the XY plane.
    fluid_longitudinal_kinetic = integrate(
        xi, area * alpha_u**2 / (2 * cfg.rho)
    )
    fluid_lateral_kinetic = integrate(
        xi, cfg.rho * area * lateral_absolute_velocity**2 / 2
    )
    fluid_potential = integrate(
        xi, cfg.rho * cfg.gravity * area**2 / (2 * cfg.width)
    )
    tank_kinetic = cfg.tank_mass * V**2 / 2 + cfg.tank_inertia * omega**2 / 2
    H = (fluid_longitudinal_kinetic + fluid_lateral_kinetic
         + fluid_potential + tank_kinetic)

    # Functional gradients of the REDUCED H: P and Ptheta are held fixed.
    # This is NOT a naive derivative at fixed V and omega!
    eh = (alpha_u**2 / (2 * cfg.rho)
          + cfg.rho * cfg.gravity * area / cfg.width
          - V * c * alpha_u
          - cfg.rho * lateral_absolute_velocity**2 / 2)
    # For the SCRIMP weighted pairing, e_u is relative velocity, NOT area*u.
    # The PDF uses the ordinary dual pairing in which e_u^PDF=area*u.
    eu = relative_u
    etheta = cfg.rho * V * integrate(
        xi, area * (relative_u * s + xi * omega * c)
    )

    # Convenient independent reconstructions of the canonical momenta.
    P_check = A + B * V + C * omega
    Ptheta_check = C * V + I * omega

    # Relative fluid viscosity: the tank's rigid motion has no x-gradient.
    du_dx = np.gradient(relative_u, xi, edge_order=2)
    viscous_power = 4 * cfg.rho * cfg.nu * integrate(
        xi, area * du_dx**2
    )

    return {
        "H": H, "V": float(V), "omega": float(omega),
        "e_h": eh, "e_u": eu, "e_theta": float(etheta),
        "relative_u": relative_u,
        "fluid_mass": cfg.rho * a0,
        "P_check": P_check, "Ptheta_check": Ptheta_check,
        "D_visc": viscous_power,
        "components": {
            "fluid_longitudinal": fluid_longitudinal_kinetic,
            "fluid_transverse": fluid_lateral_kinetic,
            "fluid_gravity": fluid_potential,
            "empty_tank_kinetic": tank_kinetic,
        },
    }


def self_test() -> None:
    """Pure NumPy checks: mass matrix, Hamiltonian gradient and parabola.

    These tests do NOT claim that the GetFEM/PETSc solver has passed.
    """
    cfg = Physics()
    cfg.validate()
    xi = np.linspace(-cfg.length / 2, cfg.length / 2, 801)
    h_equil = physical_section(xi, cfg, equilibrium=True)
    assert np.min(h_equil) > 0

    # Test 1 -- The centrifugal equilibrium is a parabola and has no
    # tangential pressure gradient (for V=0, u=0 and constant omega).
    area = cfg.width * h_equil
    P, Ptheta = initial_global_momenta(xi, cfg, h_equil)
    zero = np.zeros_like(xi)
    eq = full_energy_and_efforts(xi, area, zero, P, Ptheta, 0.0, cfg)
    defect = np.ptp(eq["e_h"])
    assert defect < 3e-11, defect
    assert abs(eq["omega"] - cfg.initial_spin) < 1e-12
    assert np.max(np.abs(eq["e_u"])) < 1e-12
    print("[OK] Centrifugal parabola: e_h spatially constant; rotation retained")

    # Test 2 -- Nontrivial asymmetric height and nonzero theta,
    # V and omega: two-by-two inertia and momenta must be exact.
    area = cfg.width * (1.3 + .08 * np.sin(2.2 * xi) + .05 * xi)
    q = .13 + .10 * np.cos(1.7 * xi)
    p, ptheta, theta = .33, .71, .31
    res = full_energy_and_efforts(xi, area, q, p, ptheta, theta, cfg)
    assert abs(res["P_check"] - p) < 1e-12
    assert abs(res["Ptheta_check"] - ptheta) < 1e-12
    assert res["D_visc"] >= 0
    print("[OK] Total linear and angular momenta: full coupled inertia")

    # Test 3 -- Explicit finite differences of the reduced Hamiltonian.
    # In the weighted pairing, dH/dq=area*e_u (rather than e_u alone).
    def H(a: np.ndarray, z: np.ndarray, pp: float, pj: float, angle: float) -> float:
        return full_energy_and_efforts(xi, a, z, pp, pj, angle, cfg)["H"]

    rng = np.random.default_rng(20261207)
    da = rng.standard_normal(xi.size) * 0.07
    dq = rng.standard_normal(xi.size) * 0.04
    dP, dJ, dt = .1, -.17, .05
    analytic = (integrate(xi, res["e_h"] * da + area * res["e_u"] * dq)
                + res["V"] * dP + res["omega"] * dJ
                + res["e_theta"] * dt)

    # IMPORTANT NUMERICAL DETAIL:
    # With real water (rho=1000), the full energy is about 1.7e4 J,
    # whereas the directional derivative is only about 1 J.
    # Using eps=2e-6 subtracts two nearly equal ~1.7e4-J values;
    # floating-point cancellation alone can produce ~1e-6 error in
    # the computed derivative.  That is NOT an error in the gradient.
    #
    # Use two larger *central* difference steps.  Their O(eps**2)
    # truncation error is small here, while cancellation is much lower.
    # Checking TWO step sizes is intentional: we do not merely relax
    # the derivative tolerance until a numerical mistake is hidden.
    max_rel = 0.0
    for eps in (1e-3, 2e-3):
        Hplus = H(area + eps * da, q + eps * dq,
                  p + eps * dP, ptheta + eps * dJ, theta + eps * dt)
        Hminus = H(area - eps * da, q - eps * dq,
                   p - eps * dP, ptheta - eps * dJ, theta - eps * dt)
        finite_diff = (Hplus - Hminus) / (2 * eps)
        rel = abs(finite_diff - analytic) / max(1.0, abs(finite_diff))
        assert rel < 2e-8, (eps, rel, finite_diff, analytic)
        max_rel = max(max_rel, rel)
    print("[OK] Hamiltonian gradient at two central-difference steps: "
          f"maximum relative error {max_rel:.2e}")

    # Test 4 -- The static parabola has the required geometric curvature.
    curvature = np.polyfit(xi, h_equil, 2)[0]
    expected = cfg.initial_spin**2 / (2 * cfg.gravity)
    assert abs(curvature - expected) < 1e-12
    print("[OK] Free surface curvature: omega^2/(2 g)")
    print("PASS_OFFLINE_ROTATING_TANK_ANALYTIC_TESTS")


# ---------------------------------------------------------------
# 3. Exact PETSc integrator selection (no solver import for self tests)
# ---------------------------------------------------------------
def petsc_integrator_options(scheme: str) -> dict[str, object]:
    """Return explicit PETSc options for one of four CONTROLLED methods.

    Why explicit options matter:
      - cn is PETSc's theta=1/2 ENDPOINT rule.
      - theta_endpoint is its redundant control, which MUST agree with cn.
      - theta_midpoint is theta=1/2 WITHOUT endpoint, a different method.
      - bdf is the already-qualified BDF2 reference.

    PETSc warns that implicit midpoint is not stiffly accurate and is
    generally unsuitable for DAEs. This switch is EXPERIMENTAL, and
    constitutive/inertia/wall residuals MUST be checked at accepted times.
    String 'false' prevents PETSc Options from treating a False as omission.
    """
    if scheme == "cn":
        return {"ts_type": "cn"}
    if scheme == "theta_midpoint":
        return {"ts_type": "theta", "ts_theta_theta": 0.5,
                "ts_theta_endpoint": "false"}
    if scheme == "theta_endpoint":
        return {"ts_type": "theta", "ts_theta_theta": 0.5,
                "ts_theta_endpoint": "true"}
    if scheme == "bdf":
        return {"ts_type": "bdf", "ts_bdf_order": 2}
    raise ValueError(f"Unknown integrator: {scheme!r}")


def describe_integrator(scheme: str) -> str:
    return {
        "cn": "TSCN = theta(0.5, endpoint=true)",
        "theta_midpoint": "TSTHETA(0.5, endpoint=false) — DAE DIAGNOSTIC ONLY",
        "theta_endpoint": "TSTHETA(0.5, endpoint=true), CN equivalence control",
        "bdf": "BDF2 (two-step reference)",
    }[scheme]


# ---------------------------------------------------------------
# 4. SCRIMP/GWFL model -- only imported when a REAL solve is requested
# ---------------------------------------------------------------
def validate_quadrature_order(order: int) -> None:
    """Validate polynomial exactness order of the 1-D Gauss rule."""
    if type(order) is not int or order < 5 or order > 19 or order % 2 != 1:
        raise ValueError("GetFEM IM_GAUSS1D order must be odd from 5 to 19")


def validate_fe_degrees(degree_h: int, degree_u: int) -> None:
    """Guard the finite, explicitly qualified 1-D CG research sweep.

    This is NOT a general stability guarantee for arbitrary CG pairs.
    We limit the pilot to degrees implemented by the pinned GetFEM FEM_PK.
    """
    if type(degree_h) is not int or type(degree_u) is not int:
        raise ValueError("FE degrees must be integers")
    if degree_h not in (1, 2, 3) or degree_u not in (1, 2, 3):
        raise ValueError("Supported research CG degrees are 1, 2 or 3")


def set_tank_initial_conditions(sys, cfg: Physics, equilibrium: bool) -> None:
    """Apply the original fluid/tank initial states in their established order.

    Keep the independent 6001-point quadrature for Ptheta(0): changing it
    would silently alter the physical initial angular momentum.
    """
    # A slight asymmetric bump excites the moving tank. The equilibrium
    # option instead creates the exact centrifugal parabola (rigid rotation).
    if equilibrium:
        init_area = (
            f"{cfg.width}*({cfg.mean_depth}+"
            f"{cfg.initial_spin**2/(2*cfg.gravity)}*"
            f"((x-{cfg.length/2})**2-{cfg.length**2}/12))"
        )
    else:
        # The bump is at xi=-0.13*L, i.e. x=(0.5-0.13)*L on [0,L].
        bump_centre_on_mesh = (0.5 - 0.13) * cfg.length
        init_area = (
            f"{cfg.width}*({cfg.mean_depth}+{cfg.bump_height}*"
            f"np.exp(-12*(x-{bump_centre_on_mesh})**2))"
        )
    sys.set_initial_value("alpha_h", init_area)
    # theta(0)=0, vt(0)=0, u(0)=0, so absolute alpha_u(0)=0.
    sys.set_initial_value("alpha_u", "0.0")
    sys.set_initial_value("P", 0.0)
    sys.set_initial_value("D", 0.0)
    sys.set_initial_value("theta", 0.0)
    # Independent quadrature for the *physical* initial total inertia.
    xi0 = np.linspace(-cfg.length / 2, cfg.length / 2, 6001)
    depth0 = physical_section(xi0, cfg, equilibrium)
    _, ptheta0 = initial_global_momenta(xi0, cfg, depth0)
    sys.set_initial_value("Ptheta", ptheta0)
    sys.gf_model.set_variable("vt", np.array([0.0]))
    sys.gf_model.set_variable("om", np.array([cfg.initial_spin]))


def set_tank_time_scheme(sys, *, MPI, final_time: float, dt: float,
                         algebraic_init: bool, integrator: dict) -> None:
    """Apply original PETSc TS and DAE initialization settings verbatim.

    In particular, keep the direct/PFEM numerical tolerances identical,
    the MPI direct solver choice and the pseudo-initializer time step.
    """
    # The algebraic initializer must not perturb the prescribed initial
    # *differential* states. SCRIMP v1.3.2 supports qualified nonlinear DAE
    # classes, but THIS new rotating model still needs native qualification.
    nmpi = MPI.COMM_WORLD.Get_size()
    scheme_opts = dict(
        ts_exact_final_time="matchstep",
        ts_adapt_type="none",
        ksp_type="gmres", pc_type="lu",
        pc_factor_mat_solver_type="mumps" if nmpi > 1 else "superlu",
        # Exactly the SAME nonlinear and linear tolerances for every
        # integrator; no reliance on run-specific PETSc default values.
        snes_atol=1e-11, snes_rtol=1e-12, snes_stol=1e-14,
        ksp_rtol=1e-12,
        t_0=0.0, t_f=float(final_time), dt=float(dt), dt_save=float(dt),
        init_step=True,
        init_step_ts_type="algebraic" if algebraic_init else "pseudo",
    )
    scheme_opts.update(integrator)
    if not algebraic_init:
        scheme_opts["init_step_dt"] = dt * dt
    sys.set_time_scheme(**scheme_opts)

def set_tank_domain(sys, *, S, gf, cfg: Physics, mesh_size: float, quadrature_order: int) -> None:
    """Create the original SCRIMP 1-D domain and set Gauss quadrature before any bricks."""
    domain = S.Domain(
        "Interval", {"L": cfg.length, "h": mesh_size},
        mesh_output_dir=sys.get_output_path("mesh", create=True),
    )
    if quadrature_order != 5:
        # Research-only workaround: SCRIMP 1.3.2 Domain has no public
        # integration-order setter and defaults to IM_GAUSS1D(5).
        # Install the chosen quadrature BEFORE assembling any bricks.
        if len(domain.get_mesh()) != 1 or domain.get_dim() != [1]:
            raise RuntimeError("Expected exactly one 1-D GetFEM mesh")
        domain._int_method[0] = gf.MeshIm(
            domain.get_mesh()[0], gf.Integ(f"IM_GAUSS1D({quadrature_order})")
        )
    sys.set_domain(domain)


def register_tank_states_ports(sys, *, S, degree_h: int, degree_u: int, viscosity_form: str) -> None:
    """Register six pH states, native FEs, wall constraints and optional PFEM port."""
    # Genuine global (lumped) DOFs: do NOT create fake FEM fields for
    # the tank momentum, centre position, angle or angular momentum.
    state_specs = [
        ("alpha_h", "Water cross-section b*h", "scalar-field", "e_h"),
        ("alpha_u", "rho times absolute longitudinal velocity", "scalar-field", "e_u"),
        ("P", "Total laboratory-X momentum", "lumped", "e_P"),
        ("D", "Laboratory-X centre position", "lumped", "e_D"),
        ("Ptheta", "Total canonical angular momentum", "lumped", "e_Ptheta"),
        ("theta", "Tank orientation around vertical", "lumped", "e_theta"),
    ]
    for name, description, kind, effort_name in state_specs:
        state = S.State(name, description, kind)
        sys.add_state(state)
        sys.add_costate(S.CoState(effort_name, "dH/d" + name, state))

    # Different field approximations support a positive depth and
    # a continuous relative-velocity trace at both closed ends.
    # The weighted q mass operator enforces area*q_dot, not (area*q)_dot.
    # Check the ACTUALLY INSTALLED degree: SCRIMP's generic FEM class may
    # fall back to CG1 if GetFEM rejects a requested descriptor. A p-study
    # must fail loudly rather than silently compare mislabeled elements.
    for name, degree in (("alpha_h", degree_h), ("alpha_u", degree_u)):
        finite_element = S.FEM(name, degree, "CG")
        sys.add_FEM(finite_element)
        if finite_element.get_order() != degree or finite_element.get_type() != "CG":
            raise RuntimeError(
                f"Requested CG{degree} for {name}, installed "
                f"{finite_element.get_type()}{finite_element.get_order()} instead"
            )
    for name in ("P", "D", "Ptheta", "theta"):
        sys.add_lumped_port(name)

    # Two algebraic global velocities are determined by the coupled
    # 2x2 inertia matrix. They must be solved WITH the liquid states.
    sys.add_port(S.Port("tank_speed", "vt", "derived D_dot", "lumped",
                        algebraic=True, substituted=True))
    sys.add_port(S.Port("tank_spin", "om", "derived theta_dot", "lumped",
                        algebraic=True, substituted=True))
    sys.add_lumped_port("tank_speed")
    sys.add_lumped_port("tank_spin")

    # Explicit wall constraints, preserving the physical ZERO RELATIVE
    # velocity u at each end. Constraining alpha_u itself would be wrong.
    for side, region in (("L", 10), ("R", 11)):
        label = "Closed wall " + side
        sys.add_control_port(S.Control_Port(
            label, "U_" + side, "Prescribed section flow",
            "Y_" + side, "Wall reaction", "scalar-field",
            region=region, position="flow",
        ))
        sys.add_FEM(S.FEM(label, 1, "CG"))

    if viscosity_form == "pfem":
        # RESISTIVE PORT (f_r,e_r) on one and the same DG space R_h.
        # Since e_u is CG(p_u), its elementwise gradient belongs to DG(p_u-1).
        # For the native 20-step qualified case: CG2/CG2 -> DG1, 40 new
        # scalar DOFs for f_r and 40 for e_r (purely algebraic variables).
        # The nonlinear constitutive product alpha_h*f_r is L2-projected
        # onto this DG space, NOT assumed to be exactly pointwise DG1.
        # This port is NOT a second physical viscous mechanism: it REPLACES
        # the original eliminated viscosity brick, never supplements it.
        sys.add_port(S.Port("Viscous dissipation", "f_r", "e_r",
                            "scalar-field", algebraic=True))
        sys.add_FEM(S.FEM("Viscous dissipation", degree_u - 1, "DG"))


def register_tank_gf_macros(sys, cfg: Physics) -> None:
    """Define the original time-dependent and physical GetFEM macros.

    Macros are registered AFTER the six state/port declarations and BEFORE
    all model bricks. Preserve the existing iteration and insertion order.
    """
    # GWFL/GF macros. GetFEM's X(1) is the physical coordinate in
    # [0,L]; xi is centred, exactly as in the PDF [-L/2,L/2].
    parameters = {
        "ell": cfg.length, "width": cfg.width, "rho": cfg.rho,
        "grav": cfg.gravity, "nu": cfg.nu,
        "Mt": cfg.tank_mass, "Jt": cfg.tank_inertia,
    }
    for name, value in parameters.items():
        sys.gf_model.add_macro(name, str(float(value)))
    sys.gf_model.add_macro("xi", "(X(1)-ell/2)")
    sys.gf_model.add_macro("urel", "(alpha_u/rho-vt*cos(theta))")
    sys.gf_model.add_macro("vtrans", "(-vt*sin(theta)+xi*om)")
    sys.gf_model.add_macro("force", f"{cfg.force_amplitude}*sin(2*pi*t)")
    sys.gf_model.add_macro("torque", f"{cfg.torque_amplitude}*sin(2*pi*t)")


def register_tank_ph_bricks(sys, *, S, viscosity_form: str) -> None:
    """Assemble the original fluid/tank pH, resistive and wall bricks.

    The bricks are created and added in the same order as in the qualified
    implementation. No expression, sign, region, dt_variables, or option
    is rewritten. Wall U controls are imposed only after registration.
    """
    # Each dynamic equation uses the convention adopted by SCRIMP:
    # a 'flow' brick is the time derivative on the LEFT, while an
    # 'effort' brick enters the RIGHT-HAND SIDE.
    bricks = [
        # (A) SIX DYNAMIC MASSES (the four mechanical scalars have
        # precisely one DOF each; /ell prevents unwanted multiplication
        # by the tank length).
        S.Brick("M_area", "alpha_h*Test_alpha_h", [1],
                dt=True, position="flow"),
        # CRITICAL: selective nonlinear time mass: area*d_t(alpha_u).
        # Without dt_variables, differentiating area*alpha_u would add
        # the NONPHYSICAL extra term alpha_u*d_t(area).
        S.Brick("M_longitudinal", "alpha_h*alpha_u*Test_alpha_u", [1],
                dt=True, linear=False, position="flow",
                dt_variables=("alpha_u",)),
        S.Brick("M_P", "P*Test_P/ell", [1], dt=True, position="flow"),
        S.Brick("M_D", "D*Test_D/ell", [1], dt=True, position="flow"),
        S.Brick("M_Ptheta", "Ptheta*Test_Ptheta/ell", [1],
                dt=True, position="flow"),
        S.Brick("M_theta", "theta*Test_theta/ell", [1],
                dt=True, position="flow"),

        # (B) THE FLUID'S WEIGHTED SKEW INTERCONNECTION.
        # alpha_h_dot = -d_x(area*e_u), with e_u=relative velocity.
        S.Brick("J_area", "alpha_h*e_u*Grad(Test_alpha_h)", [1],
                position="effort", linear=False),
        # area*alpha_u_dot = -area*d_x(e_h). This is equivalent to
        # the ordinary pairing of the PDF because area>0.
        S.Brick("J_longitudinal", "-alpha_h*Grad(e_h)*Test_alpha_u", [1],
                position="effort", linear=False),

    ]
    # (C) EXCLUSIVE CHOICE OF VISCOUS REPRESENTATION (same continuous PDE).
    # Pilot direct form:  -<4*rho*nu*alpha_h*Grad(e_u), Grad(test_q)>.
    # PFEM form: replace it by the genuinely algebraic resistive port:
    #        f_r = Grad(e_u),  e_r = 4*rho*nu*alpha_h*f_r (weak L2 projection).
    # Its signed interconnection gives -<e_r,Grad(test_q)> and
    # +<Grad(e_u),test_f_r>.  Hence the internal exchange cancels and
    # the remaining resistive power is -<e_r,f_r> <= 0.
    # NO EXPLICIT NORMAL VISCOUS TRACTION IS ADDED: the wall multiplier
    # already includes the weak boundary reaction; adding n*e_r there
    # without changing Y would double-count the same contribution.
    if viscosity_form == "direct":
        bricks.append(S.Brick("Viscosity",
                              "-4*rho*nu*alpha_h*Grad(e_u)*Grad(Test_alpha_u)",
                              [1], position="effort", linear=False))
    else:
        bricks.extend([
            S.Brick("R_pfem_momentum", "-e_r*Grad(Test_alpha_u)",
                    [1], position="effort"),
            S.Brick("R_pfem_flow", "f_r*Test_f_r", [1], position="flow"),
            S.Brick("R_pfem_gradient", "Grad(e_u)*Test_f_r",
                    [1], position="effort"),
            S.Brick("R_pfem_constitutive",
                    "(4*rho*nu*alpha_h*f_r-e_r)*Test_e_r",
                    [1], linear=False),
        ])
    bricks += [
        # (D) TWO CANONICAL MECHANICAL PAIRS + OPTIONAL FORCING.
        # P_dot= -dH/dD+F(t); D_dot= dH/dP=vt.
        S.Brick("J_P_D", "-e_D*Test_P/ell", [1], position="effort"),
        S.Brick("J_D_P", "e_P*Test_D/ell", [1], position="effort"),
        S.Brick("Applied_force", "force*Test_P/ell", [1],
                position="effort", linear=False),
        # Ptheta_dot=-dH/dtheta + M(t); theta_dot=dH/dPtheta=om.
        S.Brick("J_J_theta", "-e_theta*Test_Ptheta/ell", [1],
                position="effort"),
        S.Brick("J_theta_J", "e_Ptheta*Test_theta/ell", [1],
                position="effort"),
        S.Brick("Applied_torque", "torque*Test_Ptheta/ell", [1],
                position="effort", linear=False),

        # (E) FUNCTIONAL DERIVATIVES OF THE FULL HAMILTONIAN.
        # e_h is differentiated at CONSTANT total canonical momenta;
        # the -rho/2*vtrans^2 term is necessary for the centrifugal dish.
        S.Brick("CR_h", (
            "(alpha_u*alpha_u/(2*rho) + rho*grav*alpha_h/width"
            " - vt*cos(theta)*alpha_u - rho*vtrans*vtrans/2"
            " - e_h)*Test_e_h"
        ), [1], linear=False),
        # Conjugate to alpha_u for the WEIGHTED q mass: e_u=u.
        # In the PDF's ordinary pairing, the corresponding e_u^PDF is
        # area*u. Both versions have the same continuous water PDE.
        S.Brick("CR_u", "(urel-e_u)*Test_e_u", [1],
                linear=False),
        S.Brick("CR_P", "(vt-e_P)*Test_e_P/ell", [1]),
        S.Brick("CR_D", "-e_D*Test_e_D/ell", [1]),
        S.Brick("CR_Ptheta", "(om-e_Ptheta)*Test_e_Ptheta/ell", [1]),
        # e_theta = rho*vt*int(alpha_h*(urel*sin(theta)
        #                              + xi*om*cos(theta))) dx.
        S.Brick("CR_theta", (
            "(rho*vt*alpha_h*(urel*sin(theta)+xi*om*cos(theta))"
            "-e_theta/ell)*Test_e_theta"
        ), [1], linear=False),

        # (F) EXACT GLOBAL INERTIA RELATIONS (NOT POINTWISE constraints).
        # P = A + B*vt + C*om, with A=cos(theta)*int(area*alpha_u).
        S.Brick("Global_linear_velocity", (
            "(cos(theta)*alpha_h*alpha_u"
            " + rho*alpha_h*sin(theta)*sin(theta)*vt"
            " - rho*alpha_h*xi*sin(theta)*om"
            " + (Mt*vt-P)/ell)*Test_vt"
        ), [1], linear=False),
        # Ptheta = C*vt + I*om with I=Jt+rho*int(area*xi^2).
        S.Brick("Global_angular_velocity", (
            "(rho*alpha_h*(xi*xi*om-xi*sin(theta)*vt)"
            " + (Jt*om-Ptheta)/ell)*Test_om"
        ), [1], linear=False),
    ]

    # (G) CLOSED-WALL SKEW PORTS.
    # Each U is zero. Its conjugate multiplier Y supplies the reaction.
    # Since e_u=u, this directly imposes physical impermeability.
    # This adds constraints without artificially clamping absolute speed.
    for side, region in (("L", 10), ("R", 11)):
        bricks += [
            S.Brick("Wall_mass_" + side,
                    f"U_{side}*Test_Y_{side}", [region], position="flow"),
            S.Brick("Wall_force_" + side,
                    f"Y_{side}*Test_alpha_u", [region], position="effort"),
            S.Brick("Wall_trace_" + side,
                    f"-e_u*Test_Y_{side}", [region], position="effort"),
        ]
    for brick in bricks:
        sys.add_brick(brick)
    for side in ("L", "R"):
        sys.set_control("Closed wall " + side, "0.")


def create_scrimp_system(cfg: Physics, *, mesh_size: float, final_time: float,
                         dt: float, equilibrium: bool, output: Path,
                         scheme: str = "cn", algebraic_init: bool = True,
                         degree_h: int = 2, degree_u: int = 1,
                         quadrature_order: int = 5,
                         viscosity_form: str = "direct"):
    """Assemble all six pH states, plus two global algebraic speeds.

    Notation is deliberately close to the attached PDF:
        alpha_h = b*h
        alpha_u = rho*(u + V*cos(theta))
        P, D, Ptheta, theta = lumped canonical variables
        vt=V, om=omega = auxiliary algebraic (NOT extra ODEs)

    The two wall multipliers enforce the relative velocity u=0.
    """
    import scrimp as S
    import getfem as gf
    from mpi4py import MPI

    cfg.validate()
    if viscosity_form not in ("direct", "pfem"):
        raise ValueError("viscosity_form must be direct or pfem")
    validate_fe_degrees(degree_h, degree_u)
    validate_quadrature_order(quadrature_order)
    if any(v <= 0 or not np.isfinite(v) for v in (mesh_size, final_time, dt)):
        raise ValueError("Mesh size, final time and step must be positive")
    # Validate selection BEFORE touching GetFEM or PETSc internals.
    integrator = petsc_integrator_options(scheme)

    gf.util_trace_level(0)
    sys = S.DPHS("real")
    sys.set_output_name("rotating_swe_tank", output_dir=str(output))
    set_tank_domain(sys, S=S, gf=gf, cfg=cfg, mesh_size=mesh_size,
                    quadrature_order=quadrature_order)

    register_tank_states_ports(sys, S=S, degree_h=degree_h,
                               degree_u=degree_u, viscosity_form=viscosity_form)

    register_tank_gf_macros(sys, cfg)
    register_tank_ph_bricks(sys, S=S, viscosity_form=viscosity_form)

    set_tank_initial_conditions(sys, cfg, equilibrium)

    set_tank_time_scheme(sys, MPI=MPI, final_time=final_time, dt=dt,
                         algebraic_init=algebraic_init, integrator=integrator)
    return sys


# ---------------------------------------------------------------
# 5. Extract physical quantities: never invent synthetic solver data
# ---------------------------------------------------------------
def scalar_real(obj: Any, title: str) -> float:
    """A GetFEM scalar may be complex with negligible imaginary roundoff."""
    a = np.asarray(obj).reshape(-1)
    if a.size != 1:
        raise ValueError(f"Expected scalar for {title}: shape={a.shape}")
    z = complex(a[0])
    if abs(z.imag) > 1e-10 * max(1, abs(z.real)) or not np.isfinite(z.real):
        raise ValueError(f"Invalid physical scalar {title}={z}")
    return float(z.real)


def real_vector(obj: Any, title: str) -> np.ndarray:
    a = np.asarray(obj)
    if np.iscomplexobj(a):
        if np.max(np.abs(a.imag)) > 1e-10 * max(1, np.max(np.abs(a.real))):
            raise ValueError(f"Significantly complex physical field: {title}")
        a = a.real
    a = np.asarray(a, dtype=float)
    if not np.all(np.isfinite(a)):
        raise ValueError(f"Non-finite {title}")
    return a


def sample_solution(sys, cfg: Physics, npoints: int, *,
                    weak_eh_audit: bool = False) -> dict[str, np.ndarray]:
    """GetFEM fields / quadratures at the EXACT saved PETSc states.

    The fields are interpolated on a common 1-D plotting grid only for
    visualization. Physical integrals are assembled with GetFEM's
    integration rule, not with a plotting-grid trapezoid.
    """
    import getfem as gf

    xi = np.linspace(-cfg.length / 2, cfg.length / 2, npoints)
    mesh_points = (xi + cfg.length / 2).reshape(1, -1)
    im = sys.domain._int_method[0]
    gf_model = sys.gf_model
    a_fem = sys.ports["alpha_h"].get_fem()
    q_fem = sys.ports["alpha_u"].get_fem()

    # This optional diagnosis does NOT add a GetFEM brick or modify TS.
    # The Gram matrix is constant along the trajectory for each fixed FE
    # mesh; compute its Cholesky factor only once, not at every saved state.
    weak_eh_probe = None
    if weak_eh_audit:
        # Historical opt-in from the previous weak-e_h study. This is the
        # ONLY optional legacy dependency; the new PFEM, force/energy, media,
        # comparison and standard analysis paths are fully in this file.
        from tank_weak_eh import NativeWeakEHProbe
        weak_eh_probe = NativeWeakEHProbe(gf, gf_model, im)

    def integral_gf(expression: str, region: int = 1) -> float:
        return scalar_real(gf.asm("generic", im, 0, expression, region, gf_model),
                           expression)

    times = real_vector(sys.solution["t"], "saved time").ravel()
    values: dict[str, list[Any]] = {k: [] for k in (
        "h", "relative_u", "D", "V", "theta", "omega", "P", "Ptheta",
        "energy", "mass", "p_error", "ptheta_error", "viscous_power",
        "input_power", "wall_u_left", "wall_u_right", "min_h",
        "theta_effort", "energy_fluid_longitudinal", "energy_fluid_transverse",
        "energy_fluid_gravity", "energy_empty_tank_kinetic", "energy_surface_excess",
        # Midpoint may satisfy algebraic equations ONLY at the stage,
        # not at saved endpoints. Report native FE endpoint residuals.
        "eh_constitutive_l2", "eu_constitutive_l2",
        "eP_minus_V", "ePtheta_minus_omega", "eD_abs",
        "etheta_constitutive_abs", "e_u_wall_max",
        "Y_L_native", "Y_R_native", "wall_multiplier_power",
        # Native spatial moments permit independent OFFLINE comparison
        # of wall-inclusive force balance for any integrator; finite
        # differences of outputs are explicitly not PETSc stage rates.
        "fluid_first_moment", "fluid_yaw_inertia",
        "fluid_relative_momentum", "fluid_first_relative_momentum",
        "weak_eh_gradient", "weak_advection",
    )}
    if weak_eh_probe is not None:
        values.update({key: [] for key in (
            "eh_weak_dual_l2", "eh_weak_relative_l2",
            "eh_weak_max_moment", "eh_weak_dofs",
        )})
    for t, z in zip(times, sys.solution["z"]):
        gf_model.set_time(float(t))
        gf_model.to_variables(np.asarray(z))

        # One scalar for each real lumped DOF.
        D = scalar_real(gf_model.variable("D"), "tank position")
        V = scalar_real(gf_model.variable("vt"), "tank velocity")
        theta = scalar_real(gf_model.variable("theta"), "tank angle")
        omega = scalar_real(gf_model.variable("om"), "tank spin")
        P = scalar_real(gf_model.variable("P"), "P")
        Ptheta = scalar_real(gf_model.variable("Ptheta"), "Ptheta")

        a = real_vector(gf_model.variable("alpha_h"), "alpha_h")
        q = real_vector(gf_model.variable("alpha_u"), "alpha_u")
        h = real_vector(gf.compute_interpolate_on(a_fem, a, mesh_points),
                        "depth").reshape(-1) / cfg.width
        qu = real_vector(gf.compute_interpolate_on(q_fem, q, mesh_points),
                         "alpha_u").reshape(-1)
        rel_u = qu / cfg.rho - V * np.cos(theta)
        if np.any(h <= 0):
            raise ValueError(f"Non-positive water depth at t={t:.6g}")

        # Integrals from the native FE state, using the same quadrature
        # that SCRIMP uses to assemble the model.
        # Decompose H using the SAME native GetFEM integration rule.
        # The total Hamiltonian remains exactly the same as in v0.1.
        e_long = integral_gf("alpha_h*alpha_u*alpha_u/(2*rho)")
        e_grav = integral_gf("rho*grav*alpha_h*alpha_h/(2*width)")
        e_trans = integral_gf("rho*alpha_h*vtrans*vtrans/2")
        e_rigid = (cfg.tank_mass * V * V + cfg.tank_inertia * omega * omega)/2
        hamiltonian = e_long + e_grav + e_trans + e_rigid
        mass = cfg.rho * integral_gf("alpha_h")
        # Subtract the uniform-depth gravitational reference to expose
        # millijoule-level dynamical changes hidden under ~22 kJ of gravity.
        e_surface = e_grav - cfg.gravity * mass**2 / (
            2 * cfg.rho * cfg.width * cfg.length
        )
        # The angular effort is already an algebraic unknown in GetFEM.
        # Recording the NATIVE scalar avoids approximating its integral
        # later from only 121 plotting points.
        theta_effort = scalar_real(gf_model.variable("e_theta"), "angle co-energy")
        p_rec = (cfg.tank_mass * V
                 + integral_gf("cos(theta)*alpha_h*alpha_u"
                               "+rho*alpha_h*sin(theta)*sin(theta)*vt"
                               "-rho*alpha_h*xi*sin(theta)*om"))
        ptheta_rec = (cfg.tank_inertia * omega
                      + integral_gf("rho*alpha_h*xi*vtrans"))
        diss = 4 * cfg.rho * cfg.nu * integral_gf(
            "alpha_h*Grad(urel)*Grad(urel)"
        )
        F = cfg.force_amplitude * np.sin(2 * np.pi * t)
        T = cfg.torque_amplitude * np.sin(2 * np.pi * t)

        values["h"].append(h)
        values["relative_u"].append(rel_u)
        values["D"].append(D)
        values["V"].append(V)
        values["theta"].append(theta)
        values["omega"].append(omega)
        values["P"].append(P)
        values["Ptheta"].append(Ptheta)
        values["energy"].append(hamiltonian)
        values["mass"].append(mass)
        values["p_error"].append(p_rec - P)
        values["ptheta_error"].append(ptheta_rec - Ptheta)
        values["viscous_power"].append(diss)
        values["input_power"].append(F * V + T * omega)
        values["wall_u_left"].append(rel_u[0])
        values["wall_u_right"].append(rel_u[-1])
        values["min_h"].append(np.min(h))
        values["theta_effort"].append(theta_effort)
        values["energy_fluid_longitudinal"].append(e_long)
        values["energy_fluid_transverse"].append(e_trans)
        values["energy_fluid_gravity"].append(e_grav)
        values["energy_empty_tank_kinetic"].append(e_rigid)
        values["energy_surface_excess"].append(e_surface)

        # ACCEPTED-STATE DAE CHECKS. An implicit midpoint step can leave
        # nonlinear algebraic states inconsistent at t_n even when its
        # internal midpoint stage is perfectly converged. These norms
        # are evaluated on native GetFEM quadrature (not the plot grid).
        eh_gap = (
            "(e_h-alpha_u*alpha_u/(2*rho)-rho*grav*alpha_h/width"
            "+vt*cos(theta)*alpha_u+rho*vtrans*vtrans/2)"
        )
        eu_gap = "(e_u-urel)"
        values["eh_constitutive_l2"].append(np.sqrt(max(0., integral_gf(
            f"({eh_gap})*({eh_gap})"))))
        if weak_eh_probe is not None:
            weak_eh = weak_eh_probe.measure()
            for key, result in weak_eh.items():
                values[key].append(result)
        values["eu_constitutive_l2"].append(np.sqrt(max(0., integral_gf(
            f"({eu_gap})*({eu_gap})"))))
        values["eP_minus_V"].append(abs(scalar_real(
            gf_model.variable("e_P"), "e_P")-V))
        values["ePtheta_minus_omega"].append(abs(scalar_real(
            gf_model.variable("e_Ptheta"), "e_Ptheta")-omega))
        values["eD_abs"].append(abs(scalar_real(
            gf_model.variable("e_D"), "e_D")))
        theta_cr = integral_gf(
            "rho*vt*alpha_h*(urel*sin(theta)+xi*om*cos(theta))"
        )
        values["etheta_constitutive_abs"].append(abs(theta_effort-theta_cr))

        # The wall multiplier is a true GetFEM algebraic FE unknown.
        # It is NOT automatically a hydrostatic wall force by itself.
        y_l = integral_gf("Y_L", 10)
        y_r = integral_gf("Y_R", 11)
        e_u_l = integral_gf("e_u", 10)
        e_u_r = integral_gf("e_u", 11)
        values["Y_L_native"].append(y_l)
        values["Y_R_native"].append(y_r)
        values["e_u_wall_max"].append(max(abs(e_u_l), abs(e_u_r)))
        values["wall_multiplier_power"].append(y_l*e_u_l+y_r*e_u_r)
        values["fluid_first_moment"].append(cfg.rho * integral_gf("alpha_h*xi"))
        values["fluid_yaw_inertia"].append(cfg.rho * integral_gf("alpha_h*xi*xi"))
        values["fluid_relative_momentum"].append(cfg.rho * integral_gf("alpha_h*urel"))
        values["fluid_first_relative_momentum"].append(
            cfg.rho * integral_gf("alpha_h*xi*urel"))
        values["weak_eh_gradient"].append(integral_gf("alpha_h*Grad(e_h)"))
        values["weak_advection"].append(
            integral_gf("alpha_h*urel*Grad(alpha_u)"))
    result = {k: np.asarray(v) for k, v in values.items()}
    result["time"] = times
    result["xi"] = xi
    return result


def cumtrapz(times: np.ndarray, signal: np.ndarray) -> np.ndarray:
    out = np.zeros_like(times)
    if times.size > 1:
        dt = np.diff(times)
        out[1:] = np.cumsum(dt * (signal[1:] + signal[:-1]) / 2)
    return out


@dataclass(frozen=True)
class ReportBudget:
    """Saved-state diagnostics, computed without changing GetFEM state or IO.

    This is an accepted-node energy ledger with trapezoidal time powers,
    *not* an exact PETSc TS-stage balance. The arrays are views of data or
    derived NumPy arrays; immutability concerns the bundle, not its arrays.
    """
    time: np.ndarray
    energy: np.ndarray
    work: np.ndarray
    loss: np.ndarray
    ledger: np.ndarray
    dmass: np.ndarray
    scale_energy: float
    scale_mass: float
    max_wall: float
    diagnostics: dict[str, Any]


def compute_report_budget(data: dict[str, np.ndarray]) -> ReportBudget:
    """Compute physical budget diagnostics in one solver-free operation.

    Formulas are copied verbatim from the qualified export_report; do not
    call these saved-state trapezoids a PETSc-internal time integration.
    """
    t = data["time"]
    E = data["energy"]
    work = cumtrapz(t, data["input_power"])
    loss = cumtrapz(t, data["viscous_power"])
    ledger = E - E[0] - work + loss
    dmass = data["mass"] - data["mass"][0]
    scaleE = max(1e-14, abs(E[0]))
    scaleM = max(1e-14, abs(data["mass"][0]))
    max_wall = max(np.max(np.abs(data["wall_u_left"])),
                   np.max(np.abs(data["wall_u_right"])))
    diagnostics = {
        "number_of_saved_states": int(len(t)),
        "t_final": float(t[-1]),
        "initial_energy": float(E[0]),
        "final_energy": float(E[-1]),
        "mechanical_work": float(work[-1]),
        "viscous_energy_loss": float(loss[-1]),
        "final_energy_ledger_defect_J": float(ledger[-1]),
        "max_abs_energy_ledger_defect_J": float(np.max(np.abs(ledger))),
        "max_relative_energy_ledger_defect": float(np.max(np.abs(ledger)) / scaleE),
        "max_relative_mass_drift": float(np.max(np.abs(dmass)) / scaleM),
        "max_total_linear_momentum_mismatch": float(np.max(np.abs(data["p_error"]))),
        "max_total_angular_momentum_mismatch": float(np.max(np.abs(data["ptheta_error"]))),
        "max_relative_wall_speed": float(max_wall),
        "min_water_depth": float(np.min(data["min_h"])),
        "max_eh_constitutive_l2": float(np.max(data["eh_constitutive_l2"])),
        "max_eu_constitutive_l2": float(np.max(data["eu_constitutive_l2"])),
        "max_eP_minus_V": float(np.max(data["eP_minus_V"])),
        "max_ePtheta_minus_omega": float(np.max(data["ePtheta_minus_omega"])),
        "max_eD_abs": float(np.max(data["eD_abs"])),
        "max_etheta_constitutive_abs": float(np.max(data["etheta_constitutive_abs"])),
        "max_eu_wall_trace": float(np.max(data["e_u_wall_max"])),
        "max_wall_multiplier_power_W": float(np.max(np.abs(data["wall_multiplier_power"]))),
        "initial_spin": float(data["omega"][0]),
        "final_spin": float(data["omega"][-1]),
        "initial_theta": float(data["theta"][0]),
        "final_theta": float(data["theta"][-1]),
        "initial_translation": float(data["D"][0]),
        "final_translation": float(data["D"][-1]),
    }
    if "eh_weak_dual_l2" in data:
        diagnostics.update(
            max_eh_weak_dual_l2=float(np.max(data["eh_weak_dual_l2"])),
            max_eh_weak_relative_l2=float(np.max(data["eh_weak_relative_l2"])),
            max_eh_weak_moment=float(np.max(data["eh_weak_max_moment"])),
            eh_weak_dofs=int(data["eh_weak_dofs"][0]),
        )
    return ReportBudget(t, E, work, loss, ledger, dmass,
                        scaleE, scaleM, max_wall, diagnostics)


def write_report_data(data: dict[str, np.ndarray], cfg: Physics,
                      folder: Path, numerical_config: dict[str, Any] | None,
                      budget: ReportBudget) -> None:
    """Write the historical JSON, NPZ and CSV schemas in their original order."""
    t, work, loss, ledger = budget.time, budget.work, budget.loss, budget.ledger
    diagnostics = budget.diagnostics
    folder.mkdir(parents=True, exist_ok=True)

    # JSON retains the exact parameter names and a machine-readable verdict.
    (folder / "parameters.json").write_text(
        json.dumps(asdict(cfg), indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    # The old NPZ schema did not record whether CN or BDF was used.
    # Keep this separate from physical parameters: a numerical setting
    # is NOT part of the mathematical constitutive law.
    (folder / "run_configuration.json").write_text(
        json.dumps(numerical_config or {}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    (folder / "metrics.json").write_text(
        json.dumps(diagnostics, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    fields = dict(data)
    fields.update(dict(energy_ledger=ledger, input_work=work,
                       cumulative_viscous_loss=loss))
    np.savez_compressed(folder / "fields.npz", **fields)
    scalar_names = [k for k in fields if fields[k].ndim == 1 and k != "xi"]
    with (folder / "timeseries.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(scalar_names)
        for k in range(t.size):
            writer.writerow([f"{fields[name][k]:.12g}" for name in scalar_names])

    if "eh_weak_dual_l2" in data:
        # Full precision CSV only for the NEW optional native weak probe.
        # This is not a strong L2 norm and must not be conflated with one.
        with (folder / "weak_eh_audit.csv").open(
            "w", newline="", encoding="utf-8"
        ) as f:
            w = csv.writer(f)
            w.writerow(["time_s", "weak_dual_l2", "weak_relative_l2",
                        "weak_max_abs_moment", "strong_l2", "fe_dofs"])
            for i in range(len(t)):
                w.writerow([
                    f"{t[i]:.17g}",
                    f"{data['eh_weak_dual_l2'][i]:.17g}",
                    f"{data['eh_weak_relative_l2'][i]:.17g}",
                    f"{data['eh_weak_max_moment'][i]:.17g}",
                    f"{data['eh_constitutive_l2'][i]:.17g}",
                    int(data['eh_weak_dofs'][i]),
                ])



def plot_report_figures(data: dict[str, np.ndarray], cfg: Physics,
                        folder: Path, equilibrium: bool,
                        budget: ReportBudget, plt: Any) -> None:
    """Draw the three historical PNGs using already computed measurements."""
    t, E, work, loss = budget.time, budget.energy, budget.work, budget.loss
    ledger, dmass = budget.ledger, budget.dmass
    scaleE, scaleM = budget.scale_energy, budget.scale_mass
    # Figure 1: a human sees the liquid profile AND the effects of spin.
    fig, axs = plt.subplots(2, 1, figsize=(10, 7.2), sharex=True,
                            constrained_layout=True)
    axs[0].plot(data["xi"], data["h"][0], label="Initial water depth")
    axs[0].plot(data["xi"], data["h"][-1], label="Final water depth")
    if equilibrium:
        axs[0].plot(data["xi"], physical_section(data["xi"], cfg, True),
                    linestyle="--", label="Exact centrifugal parabola")
    axs[0].set_ylabel("Depth h [m]")
    axs[0].set_title("Free surface in the rotating tank (tank coordinates)")
    axs[0].legend()
    axs[1].plot(data["xi"], data["relative_u"][0], label="Initial u")
    axs[1].plot(data["xi"], data["relative_u"][-1], label="Final u")
    axs[1].set(xlabel="Centred tank coordinate xi [m]",
               ylabel="Relative speed u [m/s]")
    axs[1].legend()
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.savefig(folder / "01_fluid_profiles.png", dpi=160)
    plt.close(fig)

    # Figure 2: centre translation and rotation are separate mechanical DOFs.
    fig, axs = plt.subplots(2, 2, figsize=(11, 6.5), sharex=True,
                            constrained_layout=True)
    for ax, name, ylabel in zip(axs.ravel(), ("D", "V", "theta", "omega"),
                                 ("D [m]", "V [m/s]", "theta [rad]", "omega [rad/s]")):
        ax.plot(t, data[name])
        ax.set(ylabel=ylabel, xlabel="Time [s]")
        ax.grid(alpha=0.3)
    fig.suptitle("Rigid tank: translation and rotation")
    fig.savefig(folder / "02_tank_motion.png", dpi=160)
    plt.close(fig)

    # Figure 3: finite-step CN/BDF does NOT guarantee exact H conservation;
    # the measured residual and its normalization are shown explicitly.
    fig, axs = plt.subplots(2, 1, figsize=(11, 7), sharex=True,
                            constrained_layout=True)
    axs[0].plot(t, E - E[0], label="Energy change H(t)-H(0)")
    axs[0].plot(t, work - loss, label="Mechanical work - viscous loss")
    axs[0].set(ylabel="Energy [J]", title="Physical energy budget")
    axs[0].legend()
    axs[1].plot(t, ledger / scaleE, label="Energy ledger defect / |H(0)|")
    axs[1].plot(t, dmass / scaleM, label="Mass drift / initial mass")
    axs[1].set(xlabel="Time [s]", ylabel="Relative diagnostic")
    axs[1].legend()
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.savefig(folder / "03_energy_and_mass.png", dpi=160)
    plt.close(fig)



def write_report_summary(data: dict[str, np.ndarray], folder: Path,
                         budget: ReportBudget) -> None:
    """Write and print the original human-readable diagnostic summary."""
    t, E, work, loss = budget.time, budget.energy, budget.work, budget.loss
    ledger, max_wall, diagnostics = budget.ledger, budget.max_wall, budget.diagnostics
    # Human-readable summary: not only a silent collection of files.
    report = [
        "SCRIMP 1.3.2 | ROTATING + TRANSLATING SHALLOW-WATER TANK",
        "=" * 68,
        f"Saved physical states     : {len(t)}",
        f"Simulated time           : {t[0]:.6g} to {t[-1]:.6g} s",
        f"Water mass               : {data['mass'][0]:.8g} kg",
        f"Maximum relative mass drift: {diagnostics['max_relative_mass_drift']:.3e}",
        f"Minimum water depth      : {diagnostics['min_water_depth']:.8g} m",
        f"Tank translation         : D(0)={data['D'][0]:.6g} m, D(tf)={data['D'][-1]:.6g} m",
        f"Tank rotation angle      : theta(0)={data['theta'][0]:.6g} rad, theta(tf)={data['theta'][-1]:.6g} rad",
        f"Angular speed            : omega(0)={data['omega'][0]:.6g} rad/s, omega(tf)={data['omega'][-1]:.6g} rad/s",
        f"Total initial energy     : {E[0]:.9g} J",
        f"Total final energy       : {E[-1]:.9g} J",
        f"Applied mechanical work  : {work[-1]:.6g} J",
        f"Cumulative viscous loss  : {loss[-1]:.6g} J",
        f"Final energy ledger defect: {ledger[-1]:.6g} J",
        f"Max |energy ledger defect|: {diagnostics['max_abs_energy_ledger_defect_J']:.6g} J",
        f"Max relative energy-ledger defect: {diagnostics['max_relative_energy_ledger_defect']:.3e}",
        f"Fluid surface deformation energy (final): {data['energy_surface_excess'][-1]:.6g} J",
        f"Max |P - P(reconstructed)|     : {diagnostics['max_total_linear_momentum_mismatch']:.3e}",
        f"Max |Ptheta - Ptheta(reconstructed)|: {diagnostics['max_total_angular_momentum_mismatch']:.3e}",
        f"Max relative wall speed  : {max_wall:.3e} m/s",
        f"Endpoint e_h CR L2 max     : {diagnostics['max_eh_constitutive_l2']:.3e}",
        f"Endpoint e_u CR L2 max     : {diagnostics['max_eu_constitutive_l2']:.3e}",
        f"Endpoint e_theta CR max    : {diagnostics['max_etheta_constitutive_abs']:.3e}",
        f"Endpoint e_u wall trace    : {diagnostics['max_eu_wall_trace']:.3e}",
        f"Wall multiplier power max  : {diagnostics['max_wall_multiplier_power_W']:.3e} W",
        "",
        "Interpretation:",
        "  - The centrifugal term is included: xi*omega^2.",
        "  - Mass and canonical momenta come from actual GetFEM states.",
        "  - Energy ledger uses trapezoidal time QUADRATURE, not an exact CN law.",
        "  - FE-integrated energy components and native e_theta are saved for audits.",
        "  - The minimum depth reported is SAMPLED, not an elementwise FE minimum.",
        "  - The 1-D approximation neglects resolved transverse fluid motion.",
        "  - This is a new research pilot; spatial/temporal convergence is pending.",
        "",
        "Files:",
        "  timeseries.csv            One line per saved solver state",
        "  fields.npz                Full depth and relative-velocity profiles",
        "  metrics.json              Machine-readable numerical diagnostics",
        "  parameters.json           Reproducible physical parameters",
        "  run_configuration.json   CN/BDF, dt, mesh size, sampling settings",
        "  01_fluid_profiles.png     Free surface and relative velocity",
        "  02_tank_motion.png        Translation and rotation trajectories",
        "  03_energy_and_mass.png    Physical power balance and conservation",
    ]
    if "eh_weak_dual_l2" in data:
        report += [
            "",
            "NATIVE WEAK CONSTITUTIVE AUDIT (e_h):",
            f"  max dual L2 norm (M^-1): {diagnostics['max_eh_weak_dual_l2']:.6e}",
            f"  max relative weak norm : {diagnostics['max_eh_weak_relative_l2']:.6e}",
            f"  max absolute weak DOF  : {diagnostics['max_eh_weak_moment']:.6e}",
            "  strong L2 gap is an FE representation error, not this weak residual.",
            "  weak_eh_audit.csv stores every accepted-state native measurement.",
        ]
    (folder / "summary.txt").write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report), flush=True)


def export_report(data: dict[str, np.ndarray], cfg: Physics,
                  folder: Path, *, equilibrium: bool,
                  numerical_config: dict[str, Any] | None = None) -> None:
    """Publish the original native result files, without recalculating plots.

    Preserve the historic execution order for byte-identical archives and
    stable CLI behavior. A plot exception still propagates as it did before;
    separating plot failure isolation is a distinct, testable P1 change.
    """
    import matplotlib
    matplotlib.use("Agg")  # Docker/servers often have no graphical display.
    import matplotlib.pyplot as plt

    budget = compute_report_budget(data)
    write_report_data(data, cfg, folder, numerical_config, budget)
    plot_report_figures(data, cfg, folder, equilibrium, budget, plt)
    write_report_summary(data, folder, budget)



# ============================================================================
# 6. NATIVE GETFEM WALL & ENERGY DIAGNOSTICS (validated research v0.2)
# ============================================================================
# This section is intentionally kept in this SAME Python file.  It distinguishes
# (a) native FE spatial integrals, (b) one-sided CG/DG wall traces, (c) finite-
# difference candidate BDF derivatives and (d) accepted-state trapezoidal
# time integrals.  Only (a,b) are truly spatially native; (c,d) must never be
# called PETSc internal-stage power or a fully verified physical wall force.
#
# In particular, Y_L/Y_R and the hydrostatic/viscous stress contributions are
# exported SEPARATELY. Do not claim that their direct sum is the tank load.
# ============================================================================

def real_scalar(x, title):
    """Strictly real scalar from GetFEM, using original source validation."""
    return scalar_real(x,title)

def real_vec(x, title):
    """GetFEM vectors can have shape (1,N); turn them into a flat FE array."""
    return real_vector(x,title).reshape(-1)

def cell_traces(gf, fem, coefficients, x0, x1, degree):
    """One-sided derivative/values from the exact per-cell degree-p FE polynomial.

    Use interior Gauss nodes for all discontinuous port fields, avoiding
    ambiguity in evaluating a DG field at a shared mesh vertex.
    """
    if int(degree) != degree or not 0 <= degree <= 3 or x1 <= x0:
        raise ValueError("Bad degree or cell")
    nodes, _ = np.polynomial.legendre.leggauss(degree + 1)
    t = 0.5 * (nodes + 1)
    xy = (x0 + (x1 - x0) * t).reshape(1, -1)
    values = real_vec(gf.compute_interpolate_on(fem, coefficients, xy), "FE element values")
    if values.shape != t.shape:
        raise ValueError(f"GetFEM interpolation shape mismatch {values.shape} != {t.shape}")
    polynomial = np.polynomial.Polynomial.fit(t, values, deg=degree, domain=[0, 1])
    return (float(polynomial(0)), float(polynomial(1)),
            float(polynomial.deriv()(0) / (x1 - x0)),
            float(polynomial.deriv()(1) / (x1 - x0)))


def trap_cumulative(times, data):
    """Accepted-state trapezoids: NOT native PETSc stage quadrature."""
    t = np.asarray(times, dtype=float)
    f = np.asarray(data, dtype=float)
    if t.ndim != 1 or f.shape != t.shape or len(t) == 0:
        raise ValueError("Inconsistent quadrature arrays")
    if not np.all(np.isfinite(t)) or not np.all(np.isfinite(f)) or (len(t)>1 and np.any(np.diff(t)<=0)):
        raise ValueError("Invalid accepted-state sampling")
    out=np.zeros(len(t))
    if len(t)>1:
        out[1:]=np.cumsum(0.5*(f[1:]+f[:-1])*np.diff(t))
    return out


def bdf2_first_derivative(coef, t, i):
    """Candidate derivative from accepted values, assuming BE start then BDF2.

    PETSc's accepted internal TS stage data are NOT observed here. Therefore
    these derivatives test a reconstruction, not PETSc's actual stage rates.
    """
    if not 1 <= i < len(coef):
        raise ValueError("BDF derivative only for i>=1")
    dt=t[i]-t[i-1]
    if dt<=0 or not np.isfinite(dt):
        raise ValueError("Non-positive dt")
    q=np.asarray(coef[i]); qprev=np.asarray(coef[i-1])
    if q.shape != qprev.shape:
        raise ValueError("Coefficient shape changed")
    if i == 1:
        return (q-qprev)/dt
    dtprev=t[i-1]-t[i-2]
    if not np.isclose(dt,dtprev,rtol=1e-11,atol=1e-13):
        raise ValueError("This BDF2 candidate assumes uniform dt")
    return (3*q-4*qprev+np.asarray(coef[i-2]))/(2*dt)


def integrated_alpha_qdot(gf, a_fem, q_fem, area, qdot, mesh, nquad=8):
    """Independent FE interpolation and cell Gauss quadrature of alpha*qdot."""
    nodes,weights=np.polynomial.legendre.leggauss(nquad)
    t=0.5*(nodes+1)
    pts=np.concatenate([a+(b-a)*t for a,b in zip(mesh[:-1],mesh[1:])])
    pa=real_vec(gf.compute_interpolate_on(a_fem,area,pts.reshape(1,-1)),"a quad")
    pq=real_vec(gf.compute_interpolate_on(q_fem,qdot,pts.reshape(1,-1)),"qdot quad")
    if pa.shape!=pts.shape or pq.shape!=pts.shape:
        raise ValueError("FE quadrature interpolation shape mismatch")
    w=np.concatenate([0.5*(b-a)*weights for a,b in zip(mesh[:-1],mesh[1:])])
    return float(np.dot(w,pa*pq))


def integrated_alpha_eh_x(gf, a_fem, eh_fem, acoef, ehcoef, mesh, degree_h, nquad=8):
    """Reconstruct exact FE piecewise polynomial derivative of e_h by cells."""
    nodes,weights=np.polynomial.legendre.leggauss(nquad)
    t=0.5*(nodes+1)
    s=0.0
    for left,right in zip(mesh[:-1],mesh[1:]):
        xl,xr=float(left),float(right)
        qx=(xl+(xr-xl)*t).reshape(1,-1)
        a=real_vec(gf.compute_interpolate_on(a_fem,acoef,qx),"alpha quad")
        xp,_=np.polynomial.legendre.leggauss(degree_h+1)
        xp=(xp+1)/2
        ehs=real_vec(gf.compute_interpolate_on(eh_fem,ehcoef,(xl+(xr-xl)*xp).reshape(1,-1)),"eh quad")
        if a.size!=nquad or ehs.size!=degree_h+1:
            raise ValueError("Wrong GetFEM output size")
        poly=np.polynomial.Polynomial.fit(xp,ehs,deg=degree_h,domain=[0,1]); deriv=poly.deriv()(t)/(xr-xl)
        s+=float(np.dot(0.5*(xr-xl)*weights,a*deriv))
    return s




def integrated_fe_product(gf, factors, mesh, nquad=8, *, coordinate_power=0, coordinate_center=0.0):
    """Integrate a product of TRUE GetFEM FE functions elementwise.

    Parameters
    ----------
    gf:
        The native GetFEM module (or a polynomial interpolation test double).
    factors:
        Sequence of ``(mesh_fem, coefficient_vector)`` pairs.  For our
        energy-rate pairing these are ``(e_h, dot(alpha_h))`` and
        ``(alpha_h, e_u, dot(alpha_u))``.  The factors can belong to
        different FE spaces.  No plotting-grid interpolation is involved.
    mesh:
        Sorted physical element vertices, including boundaries.
    nquad:
        Gauss-Legendre nodes per element, default 8 (exact for the
        polynomial products involved in the verified CG2/DG1 case).
    coordinate_power, coordinate_center:
        Optional linear test function phi(xi)=(x-coordinate_center) when
        coordinate_power=1; default 0 means phi=1. These are precisely
        representable in the existing CG2 test space. They multiply the
        NATIVE FE coefficients; no plotting-grid derivatives are used.

    Why this is needed
    ------------------
    The reduced Hamiltonian uses a *weighted* q-pairing:

       dH = int e_h d(alpha_h) + int alpha_h e_u d(q)
            + V dP + e_D dD + omega dPtheta + e_theta dtheta.

    Naively using ``int e_u dot(q)`` would be physically incorrect.
    """
    xs=np.asarray(mesh,dtype=float)
    if xs.ndim!=1 or len(xs)<2 or np.any(~np.isfinite(xs)) or np.any(np.diff(xs)<=0):
        raise ValueError('FE product needs strictly increasing element vertices')
    if not factors or int(nquad)!=nquad or nquad<2:
        raise ValueError('FE product needs factors and at least two Gauss nodes')
    if type(coordinate_power) is not int or coordinate_power not in (0,1):
        raise ValueError('Weak moment tests support only phi=1 and phi=xi')
    if not np.isfinite(coordinate_center):
        raise ValueError('Invalid centre for coordinate test')
    nodes,weights=np.polynomial.legendre.leggauss(nquad)
    local=0.5*(nodes+1.)
    positions=np.concatenate([a+(b-a)*local for a,b in zip(xs[:-1],xs[1:])])
    weights_global=np.concatenate([0.5*(b-a)*weights for a,b in zip(xs[:-1],xs[1:])])
    product=np.ones(positions.shape,dtype=float)
    if coordinate_power == 1:
        product *= (positions-float(coordinate_center))
    for index,(fem,coeff) in enumerate(factors):
        values=real_vec(gf.compute_interpolate_on(
            fem,np.asarray(coeff),positions.reshape(1,-1)),f'FE factor {index}')
        if values.shape!=product.shape or not np.all(np.isfinite(values)):
            raise ValueError('Invalid native FE interpolation in power pairing')
        product*=values
    result=float(np.dot(weights_global,product))
    if not np.isfinite(result):
        raise ValueError('Non-finite FE product integral')
    return result

def weak_longitudinal_moment_balance(mass_term, eh_gradient_term,
                                     resistive_gradient_term, Y_left, Y_right,
                                     *, length, test):
    """Return the signed weak residual for phi=1 or phi=xi.

    This is exactly the weak longitudinal momentum brick in SCRIMP:

      int_I alpha_h * qdot * phi dxi
        = -int_I alpha_h * Grad(e_h) * phi dxi
          -int_I e_r * Grad(phi) dxi
          +Y_L phi(-L/2) + Y_R phi(+L/2).

    In the DIRECT version, e_r=4 rho nu alpha_h Grad(e_u) in the
    VISCOSITY brick; in the EXPLICIT PORT version, e_r is a genuine
    algebraic DG1 effort. Both use the same test phi in CG2.

    These are *weak moments of the equation*, not separate local tractions.
    No integration by parts is performed on the stress: that would add an
    end flux absent from the model's present weak brick and double-count
    the interpreted wall reaction unless the multiplier is shifted.

    Returns a dictionary with bulk, boundary, residual and scale;
    N for phi=1 and N m for phi=xi. Values are signed, not absolute.
    """
    vals=(mass_term,eh_gradient_term,resistive_gradient_term,Y_left,Y_right,length)
    if not all(np.isfinite(v) for v in vals) or length<=0:
        raise ValueError('Invalid physical values for weak momentum moment')
    if test == 'constant':
        left=right=1.0
        # Grad(1)=0: this contribution must vanish even when e_r is nonzero.
        viscous=0.0
    elif test == 'linear':
        left=-0.5*length
        right=+0.5*length
        # Grad(xi)=1, so the existing weak viscous brick contributes -int e_r.
        viscous=float(resistive_gradient_term)
    else:
        raise ValueError('Expected test="constant" or test="linear"')
    bulk=float(mass_term+eh_gradient_term+viscous)
    wall=float(Y_left*left+Y_right*right)
    return {'bulk':bulk,'wall':wall,'residual':bulk-wall,
            'scale':max(1.,abs(mass_term)+abs(eh_gradient_term)+abs(viscous)+
                        abs(Y_left*left)+abs(Y_right*right))}


def saved_efforts_for_power(history, state_index):
    """Return e_h and e_u at the SAME accepted state as the BDF rates.

    Why this explicit accessor exists
    ---------------------------------
    The first v0.4 diagnostic incorrectly reused ``ehcoef`` from the
    last iteration of the preceding time loop for ALL times, thereby
    contaminating the candidate power by as much as 5.36 W. It even
    made the final state look artificially better than other states.

    Read from an indexed, immutable-in-practice snapshot of the genuine
    FE vectors instead. There is deliberately no fallback to the last
    known effort; a missing time-matched snapshot is a hard failure.
    """
    if not 0 <= state_index < len(history):
        raise IndexError("Power audit needs a genuine saved-state index")
    record = history[state_index]
    if 'e_h' not in record or 'e_u' not in record:
        raise KeyError("Missing co-states in time-matched native snapshot")
    eh = np.asarray(record['e_h'], dtype=float).reshape(-1)
    eu = np.asarray(record['e_u'], dtype=float).reshape(-1)
    if not eh.size or not eu.size or not (np.all(np.isfinite(eh)) and np.all(np.isfinite(eu))):
        raise ValueError("Invalid Hamiltonian co-state coefficients")
    return eh, eu


def append_native_wall_diagnostics(row, *, gf, im, model, mesh, afem, qfem, pfem, acoef, qcoef, cfg, degree_h, degree_u, V, theta, is_port) -> None:
    """Append the two native boundary traces to ONE accepted-state row.

    This is a pure source extraction (not a new physical wall-load model):
    evaluate exactly the previous one-sided FE traces and GetFEM boundary
    multipliers, preserve the original sign conventions and key ordering.
    Caller must already have restored the SAME saved state in ``model``.
    The axial end-face terms are NOT a full wetted-shell reaction.
    """
    for side,cell,n,region in [('L',(mesh[0],mesh[1]),-1,10),('R',(mesh[-2],mesh[-1]),1,11)]:
        x0,x1=map(float,cell)
        pos=0 if side=='L' else 1
        al,ar,_,_=cell_traces(gf,afem,acoef,x0,x1,degree_h)
        ql,qr,qlx,qrx=cell_traces(gf,qfem,qcoef,x0,x1,degree_u)
        aa=[al,ar][pos]; q=[ql,qr][pos]; qx=[qlx,qrx][pos]
        u=q/cfg.rho - V*np.cos(theta)
        ux=qx/cfg.rho
        stress=4*cfg.rho*cfg.nu*aa*ux
        y=real_scalar(gf.asm('generic',im,0,'Y_'+side,region,model),'Y_'+side)
        row.update({f'alpha_wall_{side}_m2':aa,f'u_wall_{side}_mps':u,
                    f'u_x_wall_{side}_inv_s':ux,
                    f'p_hydro_{side}_N':cfg.rho*cfg.gravity*aa**2/(2*cfg.width),
                    f'Y_weak_{side}_N':y,
                    f'tau_grad_{side}_N':stress,
                    f'n_tau_grad_{side}_N':n*stress})
        if is_port:
            ecoef=real_vec(model.variable('e_r'),'e_r')
            fcoef=real_vec(model.variable('f_r'),'f_r')
            erl,err,_,_=cell_traces(gf,pfem,ecoef,x0,x1,degree_u-1)
            frl,frr,_,_=cell_traces(gf,pfem,fcoef,x0,x1,degree_u-1)
            er=[erl,err][pos]; fr=[frl,frr][pos]
            row[f'e_r_wall_{side}_N']=er
            row[f'f_r_wall_{side}_inv_s']=fr
            row[f'Y_shift_if_flux_explicit_{side}_N']=y-n*er
            row[f'e_r_vs_gradwall_{side}_N']=er-stress
    row['F_hydro_on_tank_N']=row['p_hydro_R_N']-row['p_hydro_L_N']
    row['F_hydro_on_fluid_N']=-row['F_hydro_on_tank_N']
    row['Y_weak_sum_N']=row['Y_weak_L_N']+row['Y_weak_R_N']
    row['P_Y_relative_W']=sum(row[f'Y_weak_{s}_N']*row[f'u_wall_{s}_mps'] for s in ('L','R'))
    row['P_visc_grad_relative_W']=sum(row[f'n_tau_grad_{s}_N']*row[f'u_wall_{s}_mps'] for s in ('L','R'))
    if is_port:
        row['P_er_relative_W']=(-row['e_r_wall_L_N']*row['u_wall_L_mps']
                                +row['e_r_wall_R_N']*row['u_wall_R_mps'])


def append_native_bdf_power_diagnostics(rows, *, index, gf, model,
                                        efem, afem, ufem, qfem,
                                        history, tarr, mesh, a,
                                        eh_now, eu_now, is_port) -> None:
    """Append saved-state BDF Hamiltonian/power diagnostics to one row.

    This is not a PETSc-internal stage or startup rate. Caller has just
    restored the accepted time ``index``, checked the matching stored
    co-states, and appended both longitudinal weak-momentum moments.
    Operate on the same mutable GetFEM model and preserve every numeric
    expression and output key of the qualified P1-C2 implementation.
    """
    rates={name:bdf2_first_derivative(
        [h[name] for h in history],tarr,index)
        for name in ('alpha_h','alpha_u','P','D','Ptheta','theta')}
    # Explicitly indexed co-state coefficients FIX the v0.4 bug.
    # In particular, NEVER use `ehcoef` from the last iteration
    # of the preceding loop: it belongs to t_final, not t_n.
    power_h=integrated_fe_product(gf,(
        (efem,eh_now),(afem,rates['alpha_h'])),mesh)
    power_q=integrated_fe_product(gf,(
        (afem,a),(ufem,eu_now),(qfem,rates['alpha_u'])),mesh)
    eP=real_scalar(model.variable('e_P'),'e_P')
    eD=real_scalar(model.variable('e_D'),'e_D')
    ePt=real_scalar(model.variable('e_Ptheta'),'e_Ptheta')
    etheta=real_scalar(model.variable('e_theta'),'e_theta')
    scalar_power=(eP*float(rates['P'][0])
                  +eD*float(rates['D'][0])
                  +ePt*float(rates['Ptheta'][0])
                  +etheta*float(rates['theta'][0]))
    Hdot=power_h+power_q+scalar_power
    expected=rows[index]['P_external_W']-rows[index][
        'P_diss_port_W' if is_port else 'P_diss_gradient_W']
    # The power delivered by the closed-wall multipliers, which
    # is zero when the relative wall constraints are satisfied.
    expected+=rows[index]['P_Y_relative_W']
    # The derivative of the scalar *energy samples* is not the
    # functional Hamiltonian pairing at finite dt. Their difference
    # exhibits the discrete nonlinear chain-rule defect explicitly.
    Hdiff=bdf2_first_derivative(
        [row['H_native_J'] for row in rows],tarr,index)
    rows[index].update({
        'P_Hdot_BDF_candidate_W':float(Hdot),
        'P_Hdot_area_BDF_candidate_W':float(power_h),
        'P_Hdot_longitudinal_BDF_candidate_W':float(power_q),
        'P_Hdot_lumped_BDF_candidate_W':float(scalar_power),
        'P_port_balance_target_W':float(expected),
        'P_port_balance_BDF_candidate_residual_W':float(Hdot-expected),
        'P_Hsample_BDF_candidate_W':float(Hdiff),
        'P_chain_rule_BDF_candidate_defect_W':float(Hdiff-Hdot),
    })


def native_fe_state_snapshot(model) -> dict[str, np.ndarray]:
    """Copy the ACTUAL accepted GetFEM coefficients and co-states.

    These arrays must be snapshotted at the same time and must not alias
    mutable GetFEM state storage. The existing key order and lookup sequence
    are intentionally preserved for native output equivalence.
    """
    return {
        name: real_vec(model.variable(name), name).copy()
        for name in ('alpha_h', 'alpha_u', 'P', 'D', 'Ptheta', 'theta',
                     'e_h', 'e_u')
    }


def native_current_volume(getfem, integration_method, model, expression: str) -> float:
    """Integrate on the model's CURRENT active time and FE state.

    Do not cache the GetFEM result or any prior co-state here. The same
    integrator is used both in the initial state sweep and after explicit
    model.to_variables(...) replay for accepted-state BDF diagnostics.
    """
    return real_scalar(
        getfem.asm('generic', integration_method, 0, expression, 1, model),
        expression,
    )


def append_native_weak_momentum_diagnostics(rows, *, index, gf, afem, qfem,
                                           a, qdot, mesh, volume, cfg,
                                           is_port, mass_term, eh_term) -> None:
    """Append phi=1 and phi=xi GetFEM weak-momentum moments at one saved state.

    ``mass_term`` and ``eh_term`` are evaluated in the calling routine on
    the SAME accepted state as the active GetFEM ``volume`` integration.
    No wall reaction inference is made here; these are weak projections.
    """
    yl=rows[index]['Y_weak_L_N']; yr=rows[index]['Y_weak_R_N']
    const=weak_longitudinal_moment_balance(
        mass_term,eh_term,0.0,yl,yr,length=cfg.length,test='constant')
    rows[index]['q_const_BDF_mass_N']=mass_term
    rows[index]['q_const_eh_grad_N']=eh_term
    rows[index]['q_const_reconstructed_residual_N']=const['residual']
    rows[index]['q_const_derivative_kind']='BE candidate' if index==1 else 'BDF2 candidate'

    # Independent *spatial moment* test: phi=xi. All contributions
    # here have units N*m. For the direct brick the viscous weak
    # term is 4*rho*nu*alpha_h*Grad(e_u); the port brick uses the
    # ACTUAL native DG1 e_r. Neither contribution is a boundary flux.
    q_linear=integrated_fe_product(gf,((afem,a),(qfem,qdot)),mesh,
        coordinate_power=1,coordinate_center=0.5*cfg.length)
    eh_linear=volume('xi*alpha_h*Grad(e_h)')
    visc_linear=(volume('e_r') if is_port else
                 volume('4*rho*nu*alpha_h*Grad(e_u)'))
    linear=weak_longitudinal_moment_balance(
        q_linear,eh_linear,visc_linear,yl,yr,
        length=cfg.length,test='linear')
    rows[index].update({
        'q_const_BDF_weak_bulk_N':const['bulk'],
        'q_const_BDF_weak_wall_N':const['wall'],
        'q_const_BDF_weak_scale_N':const['scale'],
        'q_linear_BDF_mass_Nm':q_linear,
        'q_linear_eh_grad_Nm':eh_linear,
        'q_linear_resistive_weak_Nm':visc_linear,
        'q_linear_BDF_weak_bulk_Nm':linear['bulk'],
        'q_linear_BDF_weak_wall_Nm':linear['wall'],
        'q_linear_BDF_weak_residual_Nm':linear['residual'],
        'q_linear_BDF_weak_scale_Nm':linear['scale'],
        'q_weak_test_status':'BE startup candidate' if index==1 else 'BDF2 accepted-state candidate',
    })


def native_energy_and_walls(system, cfg, times, states, *, degree_h, degree_u, is_port, scheme="bdf"):
    """Collect GetFEM-integrated Hamiltonian and independently traced wall data."""
    import getfem as gf
    model=system.gf_model
    im=system.domain._int_method[0]
    mesh=np.unique(np.sort(real_vec(system.domain.get_mesh()[0].pts(),"mesh nodes")))
    if len(mesh)<3 or not np.isclose(mesh[0],0) or not np.isclose(mesh[-1],cfg.length):
        raise RuntimeError(f"Unexpected FE geometry: {mesh[[0,-1]]}")
    afem=system.ports['alpha_h'].get_fem()
    qfem=system.ports['alpha_u'].get_fem()
    # Co-states are stored as named SCRIMP ports with same GetFEM finite elements.
    efem=system.ports['e_h'].get_fem() if 'e_h' in system.ports else afem
    pfem=system.ports['Viscous dissipation'].get_fem() if is_port else None
    # Native effort FE spaces are kept independently, rather than assuming
    # that an effort shares its primal state's coefficient ordering.
    ufem=system.ports['e_u'].get_fem() if 'e_u' in system.ports else qfem
    tarr=real_vec(times,'times')
    qs=[]; out=[]; history=[]

    # The helper is defined BEFORE both passes. Its model is deliberately
    # mutable: GetFEM must assemble against whichever accepted state was
    # restored most recently (not against the final state of the first pass).
    def volume(s):
        return native_current_volume(gf, im, model, s)

    for t,z in zip(tarr,states):
        model.set_time(float(t)); model.to_variables(np.asarray(z).copy())
        acoef=real_vec(model.variable('alpha_h'),'alpha_h')
        qcoef=real_vec(model.variable('alpha_u'),'alpha_u')
        ehcoef=real_vec(model.variable('e_h'),'e_h')
        qs.append(qcoef.copy())
        # BDF diagnostics use real FE snapshots, NEVER plotting-grid samples.
        # In particular, co-states are paired with rates at the SAME time.
        history.append(native_fe_state_snapshot(model))
        V=real_scalar(model.variable('vt'),'V'); omega=real_scalar(model.variable('om'),'omega')
        theta=real_scalar(model.variable('theta'),'theta')
        # Same reduced physical Hamiltonian as the documented model: includes
        # both longitudinal and transverse absolute fluid velocities.
        kinlong=volume('alpha_h*alpha_u*alpha_u/(2*rho)')
        kintrans=volume('rho*alpha_h*vtrans*vtrans/2')
        gravity=volume('rho*grav*alpha_h*alpha_h/(2*width)')
        body=0.5*cfg.tank_mass*V*V+0.5*cfg.tank_inertia*omega*omega
        H=kinlong+kintrans+gravity+body
        diss=volume('4*rho*nu*alpha_h*Grad(e_u)*Grad(e_u)')
        fext=cfg.force_amplitude*np.sin(2*np.pi*float(t))
        mext=cfg.torque_amplitude*np.sin(2*np.pi*float(t))
        row={'t':float(t),'H_native_J':H,'H_fluid_long_J':kinlong,
             'H_fluid_trans_J':kintrans,'H_gravity_J':gravity,'H_rigid_J':body,
             'P_external_W':float(fext*V+mext*omega),'P_diss_gradient_W':diss,
             'V_mps':V,'omega_radps':omega,'theta_rad':theta,
             'mass_kg':volume('rho*alpha_h')}
        if is_port:
            row['P_diss_port_W']=volume('e_r*f_r')
            row['P_diss_constitutive_W']=volume('4*rho*nu*alpha_h*f_r*f_r')
            row['P_diss_weak_gradient_W']=volume('e_r*Grad(e_u)')
        append_native_wall_diagnostics(
            row, gf=gf, im=im, model=model, mesh=mesh,
            afem=afem, qfem=qfem, pfem=pfem,
            acoef=acoef, qcoef=qcoef, cfg=cfg,
            degree_h=degree_h, degree_u=degree_u,
            V=V, theta=theta, is_port=is_port,
        )
        out.append(row)
    # BDF2 candidate rates have meaning ONLY for BDF. For CN/Theta, do not
    # silently generate a mislabeled derivative from the saved nodes.
    if scheme == "bdf":
        for i in range(1,len(out)):
            z=real_vec(states[i],f'state {i}'); model.set_time(float(tarr[i]));model.to_variables(z.copy())
            a=real_vec(model.variable('alpha_h'),'alpha_h')
            # The effort and the differentiated state MUST belong to the
            # same accepted time. Time-matching is explicit and checked.
            eh_now, eu_now = saved_efforts_for_power(history, i)
            if not np.array_equal(eh_now,real_vec(model.variable('e_h'),'e_h')):
                raise RuntimeError('e_h time-matching failure in BDF power audit')
            if not np.array_equal(eu_now,real_vec(model.variable('e_u'),'e_u')):
                raise RuntimeError('e_u time-matching failure in BDF power audit')
            qdot=bdf2_first_derivative(qs,tarr,i)
            mass_term=integrated_alpha_qdot(gf,afem,qfem,a,qdot,mesh)
            # USE THE CO-STATE OF THIS SAVED TIME, NOT A STRAY VARIABLE.
            # The v0.5 test failed here with NameError: `e` was not bound.
            # `eh_now` is verified above against the GetFEM state t_i.
            eh_term=integrated_alpha_eh_x(gf,afem,efem,a,eh_now,mesh,degree_h)
            # ------------------------------------------------------------
            # TWO WEAK TEST FUNCTIONS of the *assembled* weighted q equation.
            # The constant test has been in the research driver since v0.2.
            # The linearly varying test phi=xi (tank-centred position) now
            # supplies a SECOND independent scalar moment of the same PDE.
            # Both tests are exactly in the native CG2 test space; they do
            # not require modifying, integrating by parts, or reassembling
            # any SCRIMP brick. Candidate rates use saved-state BE/BDF2.
            # ------------------------------------------------------------
            append_native_weak_momentum_diagnostics(
                out, index=i, gf=gf, afem=afem, qfem=qfem,
                a=a, qdot=qdot, mesh=mesh, volume=volume, cfg=cfg,
                is_port=is_port, mass_term=mass_term, eh_term=eh_term,
            )

            # ------------------------------------------------------------
            # Instantaneous *semi-discrete* power diagnostic: native FE
            # Hamiltonian pairing with RECONSTRUCTED BDF state rates.
            #
            # This is deliberately not called an actual PETSc TS stage
            # residual.  PETSc internal order/step weights are not read;
            # we assume BE startup then uniform BDF2 for this diagnostic.
            # The physical test is whether the BDF candidate rates are
            # compatible with the native weak port-Hamiltonian balance.
            # ------------------------------------------------------------
            append_native_bdf_power_diagnostics(
                out, index=i, gf=gf, model=model,
                efem=efem, afem=afem, ufem=ufem, qfem=qfem,
                history=history, tarr=tarr, mesh=mesh, a=a,
                eh_now=eh_now, eu_now=eu_now, is_port=is_port,
            )
    defl=[r['H_native_J'] for r in out]
    pw=[r['P_external_W'] for r in out]
    diss=[r['P_diss_port_W'] if is_port else r['P_diss_gradient_W'] for r in out]
    work=trap_cumulative(tarr,pw)
    loss=trap_cumulative(tarr,diss)
    for i,r in enumerate(out):
        r['cumulative_external_work_J']=float(work[i])
        r['cumulative_dissipation_J']=float(loss[i])
        r['energy_accepted_trap_defect_J']=float(defl[i]-defl[0]-work[i]+loss[i])
    return out


def summarise_series(rows):
    def maximum(key):
        return float(max(abs(x[key]) for x in rows))
    mass=np.array([r['mass_kg'] for r in rows])
    result={'states':len(rows),'t_final':rows[-1]['t'],
            'max_abs_wall_relative_speed_mps':max(maximum('u_wall_L_mps'),maximum('u_wall_R_mps')),
            'max_abs_Y_relative_power_W':maximum('P_Y_relative_W'),
            'max_abs_viscous_wall_relative_power_W':maximum('P_visc_grad_relative_W'),
            'max_rel_mass_drift':float(np.max(np.abs(mass-mass[0]))/max(1.,abs(mass[0]))),
            'max_abs_energy_accepted_trap_defect_J':maximum('energy_accepted_trap_defect_J'),
            'final_energy_accepted_trap_defect_J':rows[-1]['energy_accepted_trap_defect_J'],
            'final_hamiltonian_J':rows[-1]['H_native_J'],
            'final_dissipation_W':rows[-1]['P_diss_gradient_W'],
            'max_abs_hydrostatic_tank_force_N':maximum('F_hydro_on_tank_N'),
            'max_abs_Y_sum_N':maximum('Y_weak_sum_N'),
            'max_abs_reconstructed_BDF_constant_test_N':float(max([abs(r.get('q_const_reconstructed_residual_N',0.)) for r in rows])),
            'max_abs_viscous_normal_gradient_N':max(maximum('n_tau_grad_L_N'),maximum('n_tau_grad_R_N'))}
    # Only n>=1 has reconstructed BDF rates.  Separate the first-order
    # startup from n>=2 rather than concealing a potential startup defect.
    bdf_rows=[r for r in rows if 'P_port_balance_BDF_candidate_residual_W' in r]
    if bdf_rows:
        result.update({
            'max_abs_BDF_candidate_power_residual_W':float(max(abs(r['P_port_balance_BDF_candidate_residual_W']) for r in bdf_rows)),
            'max_abs_BDF_candidate_chain_rule_defect_W':float(max(abs(r['P_chain_rule_BDF_candidate_defect_W']) for r in bdf_rows)),
            'max_abs_BDF_candidate_power_residual_after_startup_W':(
                float(max(abs(r['P_port_balance_BDF_candidate_residual_W'])
                          for r in bdf_rows[1:])) if len(bdf_rows)>1 else None),
            'derivative_provenance':'saved native FE coefficients AND time-matched co-states, assumed BE/BDF2 weights; NOT PETSc TS stages',
        })
    # Report start and post-startup separately. A very small BDF2
    # residual is evidence about the saved-node weak equation only;
    # PETSc startup/stage rates are NOT directly observed here.
    weak=[r for r in rows if 'q_linear_BDF_weak_residual_Nm' in r]
    if weak:
        last=weak[1:]
        result['weak_momentum_test_functions']=['phi=1','phi=xi']
        result['weak_momentum_derivative_provenance']='BE/BDF2 from saved native coefficient histories; not PETSc TS stage'
        result['max_abs_constant_weak_residual_with_start_N']=float(max(
            abs(r['q_const_reconstructed_residual_N']) for r in weak))
        result['max_abs_linear_weak_residual_with_start_Nm']=float(max(
            abs(r['q_linear_BDF_weak_residual_Nm']) for r in weak))
        result['max_abs_constant_weak_residual_after_start_N']=(float(max(
            abs(r['q_const_reconstructed_residual_N']) for r in last)) if last else None)
        result['max_abs_linear_weak_residual_after_start_Nm']=(float(max(
            abs(r['q_linear_BDF_weak_residual_Nm']) for r in last)) if last else None)
        result['max_abs_constant_weak_scaled_residual_after_start']=(float(max(
            abs(r['q_const_reconstructed_residual_N'])/r['q_const_BDF_weak_scale_N']
            for r in last)) if last else None)
        result['max_abs_linear_weak_scaled_residual_after_start']=(float(max(
            abs(r['q_linear_BDF_weak_residual_Nm'])/r['q_linear_BDF_weak_scale_Nm']
            for r in last)) if last else None)
    if 'P_diss_port_W' in rows[0]:
        result['max_dissipation_port_identity_W']=float(max(abs(r[k]-r['P_diss_gradient_W']) for r in rows for k in ('P_diss_port_W','P_diss_constitutive_W','P_diss_weak_gradient_W')))
        result['max_abs_er_trace_vs_gradient_N']=float(max(abs(r[f'e_r_vs_gradwall_{s}_N']) for r in rows for s in ('L','R')))
        result['max_abs_er_relative_power_W']=maximum('P_er_relative_W')
    return result


def write_csv(path, rows):
    keys=sorted(set().union(*(r.keys() for r in rows)))
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)


def evaluate_gate(base_rows,port_rows,feparity,scalars,*,atol=1e-8,rtol=2e-6):
    fail=[]
    if len(base_rows)!=len(port_rows):fail.append('Different state counts')
    if not all(x['pass'] for x in feparity.values()):fail.append('Native FE coefficient mismatch')
    if scalars.get('parity_failures'):fail.append('Mechanical quantity parity failure')
    for key in ('H_native_J','P_external_W','P_diss_gradient_W','mass_kg'):
        x=np.array([r[key] for r in base_rows]);y=np.array([r[key] for r in port_rows])
        if x.shape!=y.shape or not np.allclose(x,y,atol=atol,rtol=rtol):fail.append('Parity failure: '+key)
    for label,rows in [('direct',base_rows),('port',port_rows)]:
        summary=summarise_series(rows)
        if summary['max_abs_wall_relative_speed_mps']>1e-9:fail.append(label+': wall impermeability')
        if summary['max_rel_mass_drift']>1e-9:fail.append(label+': mass conservation')
        if summary['max_abs_Y_relative_power_W']>1e-8:fail.append(label+': multiplier relative power')
        if any(r['P_diss_gradient_W'] < -1e-8 for r in rows):fail.append(label+': negative dissipation')
    if port_rows:
        summary=summarise_series(port_rows)
        if summary['max_dissipation_port_identity_W']>1e-8:fail.append('Port dissipation identity')
    return fail



# ============================================================================
# 7. INDEPENDENT FIELD AND SCALAR COMPARISON OF NATIVE PETSc TRAJECTORIES
# ============================================================================
def observables(mod, system, times, states, *, nu, is_pfem):
    import getfem as gf
    model=system.gf_model
    im=system.domain._int_method[0]
    rows=[]
    for t,z in zip(times,states):
        model.set_time(float(t));model.to_variables(z.copy())
        def volume(expr):
            return real_scalar(gf.asm("generic",im,0,expr,1,model),expr)
        entry={"t":float(t),
               "diss_direct":volume("4*rho*nu*alpha_h*Grad(e_u)*Grad(e_u)"),
               "mass":volume("rho*alpha_h")}
        for name in ("P","D","Ptheta","theta","vt","om"):
            entry[name]=real_scalar(model.variable(name),name)
        if is_pfem:
            entry["diss_port"]=volume("e_r*f_r")
            entry["diss_constitutive"]=volume("4*rho*nu*alpha_h*f_r*f_r")
            entry["diss_gradient"]=volume("e_r*Grad(e_u)")
            entry["fr_norm2"]=volume("f_r*f_r")
            entry["er_norm2"]=volume("e_r*e_r")
        rows.append(entry)
    return rows


def compare_observables(base, pfem, *, atol=1e-8, rtol=2e-6):
    if len(base)!=len(pfem):
        raise ValueError("Different accepted state counts")
    fields=("P","D","Ptheta","theta","vt","om","mass","diss_direct")
    report={"max_differences":{},"max_rel_differences":{}}
    for key in fields:
        b=np.array([r[key] for r in base]);v=np.array([r[key] for r in pfem])
        abs_err=float(np.max(np.abs(v-b)))
        relative=float(np.max(np.abs(v-b) / np.maximum(1.,np.abs(b))))
        report["max_differences"][key]=abs_err
        report["max_rel_differences"][key]=relative
        if not np.allclose(v,b,rtol=rtol,atol=atol):
            report.setdefault("parity_failures",[]).append(key)
    return report


def compare_native_fe_fields(bsys, bt, bz, vsys, vt, vz, *, rtol=2e-6, atol=1e-8):
    """Independent comparison of the *actual* fluid coefficients on saved states."""
    if len(bt)!=len(vt):
        raise ValueError("Different time trajectories")
    results={}
    for name in ("alpha_h","alpha_u"):
        max_abs=0.;max_relative=0.;passed=True
        for t,bb,vv in zip(bt,bz,vz):
            bsys.gf_model.set_time(float(t));bsys.gf_model.to_variables(bb.copy())
            vsys.gf_model.set_time(float(t));vsys.gf_model.to_variables(vv.copy())
            b=real_vec(bsys.gf_model.variable(name),name+" baseline")
            v=real_vec(vsys.gf_model.variable(name),name+" port")
            if b.shape!=v.shape:
                raise ValueError(f"Different native FE coefficient shapes for {name}")
            max_abs=max(max_abs,float(np.max(np.abs(b-v),initial=0.)))
            max_relative=max(max_relative,float(np.max(np.abs(b-v)/np.maximum(1.,np.abs(b)),initial=0.)))
            if not np.allclose(b,v,rtol=rtol,atol=atol):
                passed=False
        results[name]={"max_abs":max_abs,"max_relative":max_relative,"pass":passed}
    return results


# ============================================================================
# 8. PRESENTATION OUTPUTS FROM ACTUALLY SAVED FE STATES (NO SYNTHETIC DATA)
# ============================================================================
# This visualization layer intentionally comes LAST: a failed GIF encoder must
# not be confused with a failure of a numerical integrator or of the PFEM laws.
# All physical values below come from (i) native GetFEM integrals collected by
# native_energy_and_walls, or (ii) an interpolation of accepted GetFEM states
# on the explicitly labeled plotting grid. The latter is for VISUALIZATION only.
#
# The time histories are accepted-state observations, *not* internal PETSc
# stage values. The wall-reaction figure deliberately leaves pressure,
# multiplier and viscous normal actions separate. There is NO claimed total
# physical tank load until its definition has been established independently.
# ============================================================================

def visualize_wall_and_power(rows: list[dict], folder: Path, label: str) -> list[str]:
    """Four annotated native-history PNGs for team review."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t = np.asarray([r["t"] for r in rows])
    def col(k):
        # CSV roundtrips encode unavailable t=0 BDF derivatives as empty text.
        # Preserve these as NaN rather than silently converting them to zero.
        values = [r.get(k, np.nan) for r in rows]
        return np.asarray([float(v) if v not in (None, "") else np.nan
                           for v in values], dtype=float)
    names = []

    fig, ax = plt.subplots(figsize=(11, 5), constrained_layout=True)
    ax.plot(t, col("P_diss_gradient_W"), label=r"Direct gradient: $4\rho\nu\alpha u_\xi^2$")
    if "P_diss_port_W" in rows[0]:
        for k, lab in (("P_diss_port_W", r"PFEM $\int e_r f_r$"),
                       ("P_diss_constitutive_W", r"Constitutive $\int 4\rho\nu\alpha f_r^2$"),
                       ("P_diss_weak_gradient_W", r"Weak $\int e_r\,\partial_\xi e_u$")):
            ax.plot(t, col(k), linestyle="--", label=lab)
    ax.set(title=f"{label}: native FE viscous power (nonnegative)",
           xlabel="Time [s]", ylabel="Dissipation [W]")
    ax.grid(alpha=0.25)
    ax.legend(loc="best", fontsize=9)
    name = "04_resistive_port_power.png"
    fig.savefig(folder/name, dpi=160); plt.close(fig); names.append(name)

    fig, axs = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True, constrained_layout=True)
    h = col("H_native_J")
    rhs = h[0] + col("cumulative_external_work_J") - col("cumulative_dissipation_J")
    axs[0].plot(t, h-h[0], label=r"$H_h(t)-H_h(0)$")
    axs[0].plot(t, rhs-h[0], linestyle="--", label="Accepted-state work - loss")
    axs[0].set(ylabel="Energy change [J]", title="Total energy vs. ACCEPTED-STATE trapezoids")
    axs[0].legend()
    axs[1].plot(t, 1e3*col("energy_accepted_trap_defect_J"), label="Energy ledger defect")
    axs[1].set(xlabel="Time [s]", ylabel="Ledger defect [mJ]")
    axs[1].legend()
    for ax in axs: ax.grid(alpha=0.25)
    fig.text(0.5, 0.005, "NOT a PETSc internal-stage power identity", ha="center", fontsize=9)
    name="05_accepted_state_energy_ledger.png"
    fig.savefig(folder/name,dpi=160);plt.close(fig);names.append(name)

    fig, axs=plt.subplots(2,1,figsize=(11,7.5),sharex=True,constrained_layout=True)
    axs[0].plot(t,col("F_hydro_on_tank_N"),label="Hydrostatic tank force (pressure expression)")
    axs[0].plot(t,col("Y_weak_sum_N"),label="Sum of weak wall multipliers")
    axs[0].plot(t,col("n_tau_grad_L_N"),label="Viscous normal action L (gradient)")
    axs[0].plot(t,col("n_tau_grad_R_N"),label="Viscous normal action R (gradient)")
    axs[0].set(ylabel="Separate force-like terms [N]",
               title="Wall contributions — DO NOT ADD AS A CERTIFIED TOTAL FORCE")
    axs[0].legend(fontsize=8,loc="best")
    axs[1].plot(t,col("P_Y_relative_W"),label="Wall multiplier × relative velocity")
    axs[1].plot(t,col("P_visc_grad_relative_W"),label="Viscous gradient × relative velocity")
    if "P_er_relative_W" in rows[0]:
        axs[1].plot(t,col("P_er_relative_W"),linestyle="--",label="PFEM e_r × relative velocity")
    axs[1].set(xlabel="Time [s]",ylabel="Relative wall power [W]")
    axs[1].legend(fontsize=8,loc="best")
    for ax in axs:ax.grid(alpha=0.25)
    name="06_wall_terms_not_total_force.png"
    fig.savefig(folder/name,dpi=160);plt.close(fig);names.append(name)

    fig,axs=plt.subplots(2,1,figsize=(11,7.5),sharex=True,constrained_layout=True)
    axs[0].plot(t,col("mass_kg")-col("mass_kg")[0],label="Mass - initial mass")
    axs[0].set(ylabel="Mass difference [kg]",title="Conservation and BDF reconstruction diagnostics")
    axs[0].legend()
    axs[1].plot(t,col("q_const_reconstructed_residual_N"),marker=".",
                label="Reconstructed constant-test residual")
    axs[1].set(ylabel="Candidate residual [N]",xlabel="Time [s]")
    axs[1].legend()
    for ax in axs:ax.grid(alpha=0.25)
    fig.text(0.5,0.005,"BDF rates reconstructed from saved states; NOT PETSc stage residuals",
             ha="center",fontsize=9)
    name="07_mass_and_candidate_momentum.png"
    fig.savefig(folder/name,dpi=160);plt.close(fig);names.append(name)

    # Scientific question: is the energy-ledger defect due to the weak
    # spatial power identity, or to the time discretization/energy chain rule?
    # The two quantities plotted here must never be conflated.
    if 'P_Hdot_BDF_candidate_W' in rows[-1]:
        fig, axs=plt.subplots(2,1,figsize=(11,7.5),sharex=True,
                             constrained_layout=True)
        axs[0].plot(t,col('P_Hdot_BDF_candidate_W'),
                    label='FE Hamiltonian pairing with candidate BDF rates')
        axs[0].plot(t,col('P_port_balance_target_W'),ls='--',
                    label=r'External power - $\mathcal{D}$ + wall port power')
        axs[0].set(title=f'{label}: power reconstructed from NATIVE FE coefficients',
                   ylabel='Instantaneous power [W]')
        axs[0].legend(fontsize=9)
        axs[1].plot(t,col('P_port_balance_BDF_candidate_residual_W'),marker='.',
                    label='Candidate semi-discrete power residual')
        axs[1].plot(t,col('P_chain_rule_BDF_candidate_defect_W'),marker='x',
                    label='Discrete energy chain-rule defect')
        axs[1].set(xlabel='Saved time [s]',ylabel='Power discrepancy [W]')
        axs[1].legend(fontsize=9)
        for ax in axs:ax.grid(alpha=0.25)
        fig.text(0.5,0.004,
          'Reconstructed BE/BDF2 derivatives from SAVED states — NOT PETSc internal stage rates',
          ha='center',fontsize=8)
        name='10_BDF_candidate_power_and_chain_rule.png'
        fig.savefig(folder/name,dpi=160);plt.close(fig);names.append(name)
    return names


def visualize_weak_momentum_tests(rows: list[dict], folder: Path, label: str) -> str | None:
    """Plot the two signed native weak-moment checks, not local wall loads.

    One CG test phi=1 probes net longitudinal balance (N).
    The other phi=xi probes its centred spatial moment (N*m).
    The viscous term occurs only in the second test, because phi'=1.
    Present bulk vs wall contributions AND their residual: this prevents
    a small residual from hiding cancellation of large physical terms.
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    tested=[r for r in rows if 'q_linear_BDF_weak_residual_Nm' in r]
    if not tested:
        return None
    t=np.asarray([r['t'] for r in tested])
    fig,axs=plt.subplots(2,2,figsize=(13,8),sharex=True,
                         constrained_layout=True)
    for j,(test,unit) in enumerate((('const','N'),('linear','N m'))):
        if test=='const':
            bulk='q_const_BDF_weak_bulk_N';wall='q_const_BDF_weak_wall_N'
            residual='q_const_reconstructed_residual_N';title='Weak test phi=1'
        else:
            bulk='q_linear_BDF_weak_bulk_Nm';wall='q_linear_BDF_weak_wall_Nm'
            residual='q_linear_BDF_weak_residual_Nm';title='Weak test phi=xi'
        b=np.asarray([r[bulk] for r in tested]);w=np.asarray([r[wall] for r in tested])
        r=np.asarray([r[residual] for r in tested]);
        axs[j,0].plot(t,b,label='Volume terms (inertia + effort + weak resistance)')
        axs[j,0].plot(t,w,ls='--',label='Weak Lagrange multiplier moments')
        axs[j,0].set(title=title+': volume vs boundary',ylabel=f'Balance [{unit}]')
        axs[j,0].legend(fontsize=8);axs[j,0].grid(alpha=.3)
        axs[j,1].plot(t,r,label='volume - weak boundary')
        axs[j,1].axhline(0,color='gray',ls=':',lw=.8)
        axs[j,1].set(title=title+': signed residual',ylabel=f'Residual [{unit}]')
        axs[j,1].grid(alpha=.3)
        if len(t)>1:
            axs[j,1].axvline(t[0],color='tab:orange',lw=1,ls=':',
                             label='assumed BE first step')
            axs[j,1].legend(fontsize=8)
        for ax in axs[j]:ax.set_xlabel('Accepted-state time [s]')
    fig.suptitle(label+': two CG weak longitudinal tests; reconstructed saved-state BDF, NOT PETSc TS stages',fontsize=12)
    name='11_weak_momentum_constant_and_linear.png'
    fig.savefig(folder/name,dpi=160);plt.close(fig)
    return name


def visualize_space_time(data: dict[str, np.ndarray], folder: Path, label: str) -> list[str]:
    """Space-time images: each pixel is an interpolation of a TRUE saved FE state."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t=np.asarray(data["time"]); x=np.asarray(data["xi"])
    if t.size<2 or x.size<2:return []
    fig,axs=plt.subplots(2,1,figsize=(11,7.5),sharex=True,constrained_layout=True)
    for ax,key,title,unit in [(axs[0],"h","Free-surface depth","m"),
                               (axs[1],"relative_u","Relative fluid velocity","m/s")]:
        z=np.asarray(data[key]);assert z.shape==(t.size,x.size)
        art=ax.pcolormesh(x,t,z,shading="auto")
        fig.colorbar(art,ax=ax,label=unit)
        ax.set(title=title,ylabel="Time [s]")
    axs[1].set_xlabel("Tank-fixed coordinate ξ [m]")
    path="08_fluid_space_time_native_samples.png"
    fig.suptitle(label+": actual accepted FE states")
    fig.savefig(folder/path,dpi=160);plt.close(fig)
    return [path]


def write_gifs_from_native_data(data: dict[str,np.ndarray], folder: Path,
                                *, max_frames: int=48, fps: int=8) -> list[str]:
    """Two explanatory GIFs generated from accepted PETSc states.

    GIF 1 is the liquid h(ξ,t),u(ξ,t) in tank coordinates.
    GIF 2 shows the *unamplified* geometric tank orientation/translation and
    an indicator moving along the D(t), θ(t) time histories.
    A sub-sample of accepted states is chosen if there are many time steps;
    interpolation in time is NEVER introduced, nor synthetic trajectories.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.animation as animation
    from matplotlib.patches import Polygon

    t=np.asarray(data["time"]);xi=np.asarray(data["xi"])
    h=np.asarray(data["h"]);u=np.asarray(data["relative_u"])
    D=np.asarray(data["D"]);th=np.asarray(data["theta"])
    if len(t)<2 or max_frames<2 or fps<=0:return []
    frames=np.unique(np.linspace(0,len(t)-1,num=min(len(t),max_frames),dtype=int))
    def padded(v):
        lo=float(np.min(v));hi=float(np.max(v));delta=max(1e-9,0.08*(hi-lo))
        return lo-delta,hi+delta
    images=[]
    fig,axs=plt.subplots(2,1,figsize=(10,6.5),sharex=True,constrained_layout=True)
    line_h,=axs[0].plot(xi,h[0]);line_u,=axs[1].plot(xi,u[0])
    axs[0].set_ylim(*padded(h));axs[1].set_ylim(*padded(u))
    axs[0].set_ylabel("Depth h [m]");axs[1].set_ylabel("Relative speed u [m/s]")
    axs[1].set_xlabel("Tank-fixed ξ [m]")
    for ax in axs:ax.grid(alpha=0.25)
    title=fig.suptitle("")
    def update_fluid(k):
        line_h.set_ydata(h[k]);line_u.set_ydata(u[k]);
        title.set_text(f"Native FEM sloshing  •  t = {t[k]:.5g} s  •  saved step {k}")
        return [line_h,line_u,title]
    movie=animation.FuncAnimation(fig,update_fluid,frames=frames,interval=1000/fps,
                                  blit=False,repeat=True)
    fn="01_fluid_surface_and_velocity.gif"
    movie.save(folder/fn,writer=animation.PillowWriter(fps=fps))
    plt.close(fig);images.append(fn)

    fig,axs=plt.subplots(2,1,figsize=(10,7),constrained_layout=True)
    ax=axs[0];hx=0.5*float(xi[-1]-xi[0]);wy=hx*0.20
    extrema=max(hx*1.35,float(np.max(np.abs(D)))+hx*1.1)
    ax.set(xlim=(-extrema,extrema),ylim=(-extrema*0.45,extrema*0.45),
           aspect="equal",xlabel="Laboratory X [m]",ylabel="Laboratory Y [m]")
    ax.grid(alpha=0.2)
    shape=Polygon(np.zeros((4,2)),fill=False,linewidth=2)
    ax.add_patch(shape)
    trace_ax=axs[1];trace_ax.plot(t,1000*D,label="Tank centre D [mm]")
    angle_ax=trace_ax.twinx();angle_ax.plot(t,np.degrees(th),linestyle="--",
                                          label="Tank yaw θ [deg]")
    trace_ax.set(xlabel="Time [s]",ylabel="D [mm]")
    angle_ax.set_ylabel("θ [deg]")
    trace_ax.grid(alpha=0.25)
    d_dot,=trace_ax.plot([t[0]],[1000*D[0]],marker="o",linestyle="None")
    th_dot,=angle_ax.plot([t[0]],[np.degrees(th[0])],marker="o",linestyle="None")
    title=fig.suptitle("")
    def update_body(k):
        verts=np.array([[-hx,-wy],[hx,-wy],[hx,wy],[-hx,wy]])
        R=np.array([[np.cos(th[k]),-np.sin(th[k])],
                    [np.sin(th[k]),np.cos(th[k])]])
        shape.set_xy(verts@R.T+np.array([D[k],0]))
        d_dot.set_data([t[k]],[1000*D[k]])
        th_dot.set_data([t[k]],[np.degrees(th[k])])
        title.set_text(f"Rigid tank — actual scale, no amplified motion  •  t = {t[k]:.5g} s")
        return [shape,d_dot,th_dot,title]
    movie=animation.FuncAnimation(fig,update_body,frames=frames,interval=1000/fps,
                                  blit=False,repeat=True)
    fn="02_rigid_tank_translation_and_yaw.gif"
    movie.save(folder/fn,writer=animation.PillowWriter(fps=fps))
    plt.close(fig);images.append(fn)
    return images


def write_wall_history_gif(rows: list[dict], folder: Path, *, max_frames: int=48,
                           fps: int=8) -> str:
    """Animate REAL native wall contributions with a moving accepted-time cursor.

    This is especially helpful during talks: pressure-resultant, weak multiplier
    and viscous normal stresses are displayed INDEPENDENTLY. A moving marker
    follows the actual saved data; it does not interpolate physical states.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.animation as animation

    t = np.asarray([float(r['t']) for r in rows])
    def c(k): return np.asarray([float(r[k]) for r in rows])
    columns = [('F_hydro_on_tank_N', 'Hydrostatic candidate'),
               ('Y_weak_sum_N', 'Weak multiplier sum'),
               ('n_tau_grad_L_N', 'Normal viscous L'),
               ('n_tau_grad_R_N', 'Normal viscous R')]
    fig,ax=plt.subplots(figsize=(11,6),constrained_layout=True)
    artists=[]
    for key,label in columns:
        y=c(key)
        line,=ax.plot(t,y,label=label)
        marker,=ax.plot([t[0]],[y[0]],marker='o',linestyle='None',
                        color=line.get_color())
        artists.append((marker,y))
    cursor=ax.axvline(t[0],linestyle=':',color='gray')
    ax.set(title='Native wall terms — NO certified total force',
           xlabel='Time [s]', ylabel='Separate contributions [N]')
    ax.legend(loc='best',fontsize=9);ax.grid(alpha=0.25)
    ttl=fig.suptitle('')
    frames=np.unique(np.linspace(0,len(t)-1,num=min(len(t),max_frames),dtype=int))
    def update(i):
        cursor.set_xdata([t[i],t[i]])
        for marker,y in artists:marker.set_data([t[i]],[y[i]])
        ttl.set_text(f'Accepted native state {i} • t={t[i]:.5g} s')
        return [cursor,ttl]+[m for m,_ in artists]
    movie=animation.FuncAnimation(fig,update,frames=frames,interval=1000/fps,
                                  blit=False,repeat=True)
    name='03_wall_contributions_native.gif'
    movie.save(folder/name,writer=animation.PillowWriter(fps=fps))
    plt.close(fig)
    return name


def render_html_overview(report: dict, graphics: list[str], gifs: list[str]) -> str:
    """Render the existing evidence page without touching the filesystem.

    Keep its labels, escaping, ordering, and markup byte-for-byte identical
    to the native-qualified baseline. HTML is presentational, not a power
    balance or a numerical acceptance gate.
    """
    from html import escape
    def e(v): return escape(str(v))
    titles={
        "04_resistive_port_power.png":"Native dissipative power and PFEM identity",
        "05_accepted_state_energy_ledger.png":"Hamiltonian/work/dissipation: accepted-state diagnostic",
        "06_wall_terms_not_total_force.png":"Hydrostatic, viscous and multiplier terms (not a total-force claim)",
        "07_mass_and_candidate_momentum.png":"Mass conservation and reconstructed BDF candidate",
        "08_fluid_space_time_native_samples.png":"Depth and relative velocity, accepted FE samples",
        "09_direct_vs_pfem.png":"Direct/PFEM energy, dissipation and reactions",
        "01_fluid_surface_and_velocity.gif":"Genuine fluid free-surface and velocity animation",
        "02_rigid_tank_translation_and_yaw.gif":"Rigid-body response; geometry displayed at true scale",
        "03_wall_contributions_native.gif":"Time evolution of separate wall contributions (not a total force)",
        "10_BDF_candidate_power_and_chain_rule.png":"Native FE Hamiltonian pairing vs reconstructed BE/BDF2 power and chain-rule defect",
        "11_weak_momentum_constant_and_linear.png":"Two exact CG weak tests: phi=1 (net force) and phi=xi (spatial moment). Saved-node BDF residuals, not physical local wall forces.",
    }
    media='\n'.join('<section><h2>'+e(titles.get(p,p))+'</h2><img src="'+e(p)+
                    '" loading="lazy" style="width:100%;max-width:980px"></section>'
                    for p in (graphics+gifs))
    state=e(report.get('status','UNKNOWN'))
    limitations=report.get('scientific_limitations',[])
    notes=''.join('<li>'+e(x)+'</li>' for x in limitations)
    html=f'''<!doctype html><html lang="en"><head><meta charset="utf-8">
<title>SCRIMP PFEM tank: native research evidence</title><style>
body{{max-width:1080px;margin:2em auto;padding:0 1.2em;font:16px/1.5 system-ui,sans-serif;background:#fafafa;color:#151c27}}
h1{{font-size:2em}}section{{background:#fff;margin:2em 0;padding:1.2em;border-radius:12px;border:1px solid #ddd}}
img{{height:auto;object-fit:contain}}code{{background:#edf1f6;padding:2px 6px}}
</style></head><body><h1>Moving/rotating tank — PFEM native run</h1>
<p><b>Status:</b> <code>{state}</code></p>
<p>All graphics show <b>actual accepted finite-element states or GetFEM integrals</b>. No simulated motion is invented.</p>
<section><h2>Scientific limits</h2><ul>{notes}</ul></section>{media}
<section><h2>Data and reproduction</h2><p>Read <code>report.json</code>,
<code>direct/</code>, <code>pfem/</code> (comparison), <code>*.csv</code> and
<code>*.npz</code> for exact evidence. The research source and SHA-256 are in the report.</p></section>
</body></html>'''
    return html


def create_html_overview(folder: Path, report: dict, graphics: list[str], gifs: list[str]):
    """Write the historical index.html schema using the pure renderer."""
    (folder/'index.html').write_text(
        render_html_overview(report, graphics, gifs), encoding='utf-8')



def comparison_figure(direct: list[dict], pfem: list[dict], folder: Path) -> str:
    """Single figure makes differences small/large in physical units, not normalized by H(0)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t=np.asarray([r['t'] for r in direct])
    def a(rows,k):return np.array([r[k] for r in rows])
    fig,axs=plt.subplots(3,2,figsize=(13,10),sharex=True,constrained_layout=True)
    for (ax,diff_ax),key,unit,title in zip(axs,
                     ['H_native_J','P_diss_gradient_W','Y_weak_sum_N'],
                     ['J','W','N'],
                     ['Total Hamiltonian','Dissipation power','Weak wall multipliers (sum)']):
        y0=a(direct,key); y1=a(pfem,key)
        ax.plot(t,y0,label='Eliminated viscosity')
        ax.plot(t,y1,linestyle='--',label='Explicit PFEM port')
        ax.set(ylabel=unit,title=title)
        ax.grid(alpha=0.25);ax.legend(fontsize=8)
        # Plot the DIFFERENCE too: two almost identical curves can look
        # convincing while hiding a small but scientifically meaningful drift.
        difference=y1-y0
        diff_ax.plot(t,difference,label='PFEM - direct')
        diff_ax.axhline(0,linestyle=':',linewidth=1)
        diff_ax.set(ylabel=f'Difference [{unit}]',
                    title=f'Max |difference| = {np.max(np.abs(difference)):.3e} {unit}')
        diff_ax.grid(alpha=0.25)
    axs[-1,0].set_xlabel('Time [s]')
    axs[-1,1].set_xlabel('Time [s]')
    fig.suptitle('Direct and PFEM comparison: values AND signed discrepancies')
    fig.savefig(folder/'09_direct_vs_pfem.png',dpi=160);plt.close(fig)
    return '09_direct_vs_pfem.png'

# ============================================================================
# 9. SINGLE UNIFIED COMMAND LINE: original pilot + native PFEM qualification
# ============================================================================
AIRCRAFT_CANDIDATE = {
    # Discussion candidate, not an actual aircraft design or validated Jet A-1
    # constitutive law. The local formulation remains 1-D and hydrostatic.
    'length':2.5,'width':0.8,'rho':800.,'gravity':9.81,'nu':1.8e-6,
    'tank_mass':120.,'tank_inertia':68.9,'mean_depth':0.40,
    'bump_height':0.025,'initial_spin':0.05,
    'force_amplitude':500.,'torque_amplitude':20.,
}


def physical_configuration(args):
    """Presets are transparent; command-line overrides always win."""
    base = dict(AIRCRAFT_CANDIDATE) if args.physics_preset == 'aircraft' else asdict(Physics())
    for field in base:
        value=getattr(args,field,None)
        if value is not None:
            base[field]=value
    cfg=Physics(**base)
    cfg.validate()
    return cfg


def source_identity():
    path=Path(__file__).resolve()
    return {'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'format':'one Python file; no AST clone; no SCRIMP library edits'}


def run_native_case(*, cfg, args, folder, viscosity_form):
    """Exactly one native coupled fluid/rigid-tank simulation.

    Saves original pilot's CSV/NPZ/PNG outputs, then the v0.2 native wall
    audit and figures. The numerical equations are identical to the earlier
    qualified direct/port forms. No physical tank/bending beam is presumed.
    """
    folder.mkdir(parents=True,exist_ok=False)
    sys = create_scrimp_system(cfg,mesh_size=args.mesh_size,
        final_time=args.final_time,dt=args.dt,equilibrium=args.equilibrium,
        output=folder,scheme=args.scheme,algebraic_init=not args.pseudo_init,
        degree_h=args.degree_h,degree_u=args.degree_u,
        quadrature_order=args.quadrature_order,viscosity_form=viscosity_form)
    sys.solve()
    init=getattr(sys,'initialization_report',None)
    if not args.pseudo_init and (not isinstance(init,dict) or init.get('status')!='PASS'
        or not init.get('differential_initial_exact',False)):
        raise RuntimeError(f'Native algebraic initialization not qualified: {init}')
    if int(getattr(sys,'last_ts_converged_reason',1))<=0:
        raise RuntimeError('PETSc time solver did not converge')
    times=real_vec(sys.solution['t'],'accepted times')
    states=[real_vec(z,'accepted state') for z in sys.solution['z']]
    if not len(times)==len(states) or len(times)<2 or np.any(np.diff(times)<=0):
        raise RuntimeError('Saved PETSc times/states are inconsistent')
    if not np.isclose(times[-1],args.final_time,rtol=0,atol=max(1e-10,args.dt*1e-6)):
        raise RuntimeError(f'Final time does not match request: {times[-1]}')
    data=sample_solution(sys,cfg,args.points,weak_eh_audit=args.weak_eh_audit)
    export_report(data,cfg,folder,equilibrium=args.equilibrium,
        numerical_config={
            'scheme':args.scheme,'viscosity_form':viscosity_form,
            'mesh_size_m':args.mesh_size,'dt_s':args.dt,
            'final_time_s':args.final_time,'degree_h':args.degree_h,
            'degree_u':args.degree_u,'quadrature_order_1d':args.quadrature_order,
            'physics_preset':args.physics_preset,'mpi_ranks':'see solver log',
            'diagnostics':{'saved_node_energy':'trapezoid, NOT native TS stages',
                           'hydrostatic_wall_load':'not validated',
                           'beam_coupling':'not implemented'},
        })
    rows=None
    if args.wall_audit or args.compare_pfem:
        rows=native_energy_and_walls(sys,cfg,times,states,
            degree_h=args.degree_h,degree_u=args.degree_u,
            is_port=(viscosity_form=='pfem'),scheme=args.scheme)
        write_csv(folder/'wall_energy_native.csv',rows)
        (folder/'wall_energy_summary.json').write_text(
            json.dumps(summarise_series(rows),indent=2)+'\n',encoding='utf-8')
    return {'system':sys,'times':times,'states':states,'data':data,'rows':rows,
            'initializer':init or {'status':'PSEUDO_UNQUALIFIED'},
            'viscosity_form':viscosity_form}


def scientific_limitations(args):
    limitations=[
        'This code implements only the coupled 1-D fluid + translating/yawing rigid tank; beam coupling is not implemented.',
        'PFEM port and direct viscosity were natively compared on a serial 20-step BDF2 CG2/CG2--DG1 Q9 case; other scenarios need independent qualification.',
        'The accepted-node energy ledger uses time trapezoids, NOT actual PETSc TS internal-stage power.',
        'Hydrostatic wall pressure, normal viscous traction and weak multipliers are deliberately separated; no certified complete wall force/torque yet.',
        'The BDF2 longitudinal and Hamiltonian power candidates use saved FE coefficients, NOT native PETSc internal TS stage derivatives.',
        'Weak tests phi=1 and phi=xi sample two exactly representable CG functions; they do NOT reconstruct independent local wall tractions.',
        'The one-dimensional narrow-width fuel model is a research approximation, not physical aircraft/flight validation.',
    ]
    if args.physics_preset=='aircraft':
        limitations.append('Jet A-1/aircraft parameters are exploratory conference options and have NOT been qualified in this configuration.')
    if args.scheme=='theta_midpoint':
        limitations.append('Non-endpoint midpoint can leave saved DAE algebraic endpoints inconsistent; do not treat as qualified.')
    return limitations


def generate_media(case,folder,args,*,compare_partner=None):
    files=[];gifs=[];warnings=[]
    try:
        if case['rows'] is not None:
            files+=visualize_wall_and_power(case['rows'],folder,case['viscosity_form'])
            weak_moment_figure=visualize_weak_momentum_tests(
                case['rows'],folder,case['viscosity_form'])
            if weak_moment_figure is not None:
                files.append(weak_moment_figure)
        files+=visualize_space_time(case['data'],folder,case['viscosity_form'])
        if compare_partner is not None and case['rows'] is not None and compare_partner['rows'] is not None:
            files.append(comparison_figure(compare_partner['rows'],case['rows'],folder))
    except Exception as exc:
        warnings.append('PNG research plots: '+repr(exc))
    if not args.no_gifs:
        try:
            gifs=write_gifs_from_native_data(case['data'],folder,
                                             max_frames=args.gif_frames,fps=args.gif_fps)
            if case['rows'] is not None:
                gifs.append(write_wall_history_gif(case['rows'],folder,
                            max_frames=args.gif_frames,fps=args.gif_fps))
        except Exception as exc:
            warnings.append('GIF media (does NOT invalidate numerical simulation): '+repr(exc))
    return files,gifs,warnings


def run_unified(args):
    import traceback
    output=args.output_dir.resolve()
    if output.exists():
        if any(output.iterdir()) and not args.overwrite:
            raise ValueError(f'Nonempty output directory refused: {output}. Choose a NEW directory.')
        if args.overwrite:
            # Explicit, and only after spelling out the intentional operation.
            # Do not silently erase scientific evidence of earlier runs.
            raise ValueError('--overwrite is disabled for this research campaign; choose a NEW --output-dir')
    output.mkdir(parents=True,exist_ok=True)
    cfg=physical_configuration(args)
    result={'status':'INCOMPLETE_OR_FAILED','parameters':asdict(cfg),
            'configuration':{k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
            'source':source_identity(), 'scientific_limitations':scientific_limitations(args),
            'figures':[],'gifs':[],'warnings':[]}
    try:
        if args.compare_pfem:
            print('=== INDEPENDENT NATIVE DIRECT vs PFEM RUNS ===',flush=True)
            if args.scheme=='theta_midpoint':
                raise ValueError('Nonendpoint midpoint disallowed for PFEM qualification: saved DAE endpoints can be invalid')
            print('[1/2] Native direct viscosity',flush=True)
            direct=run_native_case(cfg=cfg,args=args,folder=output/'direct',viscosity_form='direct')
            print('[2/2] Native explicit resistive port f_r/e_r',flush=True)
            pfem=run_native_case(cfg=cfg,args=args,folder=output/'pfem',viscosity_form='pfem')
            if not np.allclose(direct['times'],pfem['times'],rtol=0,atol=1e-12):
                raise RuntimeError('Native accepted times differ')
            # Reuse v0.1 and v0.2 parity gates without the AST clone.
            fields=compare_native_fe_fields(direct['system'],direct['times'],direct['states'],
                                            pfem['system'],pfem['times'],pfem['states'],
                                            rtol=args.rtol)
            b=observables(None,direct['system'],direct['times'],direct['states'],nu=cfg.nu,is_pfem=False)
            v=observables(None,pfem['system'],pfem['times'],pfem['states'],nu=cfg.nu,is_pfem=True)
            scalar=compare_observables(b,v,rtol=args.rtol)
            dr=direct['rows']; pr=pfem['rows']
            fail=evaluate_gate(dr,pr,fields,scalar,rtol=args.rtol)
            result['direct']={'initializer':direct['initializer'],'wall_summary':summarise_series(dr)}
            result['pfem']={'initializer':pfem['initializer'],'wall_summary':summarise_series(pr)}
            result['field_parity']=fields;result['scalar_parity']=scalar
            result['energy_max_abs_parity_J']=float(max(abs(a['H_native_J']-b['H_native_J']) for a,b in zip(dr,pr)))
            result['wall_sum_max_abs_parity_N']=float(max(abs(a['Y_weak_sum_N']-b['Y_weak_sum_N']) for a,b in zip(dr,pr)))
            # Report diagnostics independently of the PASS parity gate:
            # an unknown/nonzero candidate power residual is SCIENTIFIC
            # evidence, not an excuse to claim PETSc stage-power closure.
            for label,history_rows in (('direct',dr),('pfem',pr)):
                diagnostic=summarise_series(history_rows)
                if 'max_abs_BDF_candidate_power_residual_W' in diagnostic:
                    print(f"BDF CANDIDATE POWER ({label}): "
                          f"max residual={diagnostic['max_abs_BDF_candidate_power_residual_W']:.6g} W; "
                          f"after startup={diagnostic['max_abs_BDF_candidate_power_residual_after_startup_W']}; "
                          "NOT actual PETSc TS stage data",flush=True)
                if 'max_abs_linear_weak_residual_after_start_Nm' in diagnostic:
                    print(f"WEAK MOMENT TESTS ({label}): "
                          f"phi=1 after startup={diagnostic['max_abs_constant_weak_residual_after_start_N']:.6g} N; "
                          f"phi=xi after startup={diagnostic['max_abs_linear_weak_residual_after_start_Nm']:.6g} N m; "
                          "NOT internal PETSc TS rates; NOT local wall stresses",flush=True)
            if not all(x.get('status')=='PASS' for x in (direct['initializer'],pfem['initializer'])) and not args.pseudo_init:
                fail.append('Initialization did not pass')
            result['problems']=fail
            result['status']='PASS_PFEM_DIRECT_PARITY_AND_WALL_DIAGNOSTICS' if not fail else 'FAIL_NUMERICAL_GATES'
            files,gifs,warns=generate_media(pfem,output,args,compare_partner=direct)
        else:
            print(f'=== SINGLE NATIVE {args.viscosity_form.upper()} RUN ===',flush=True)
            solo=run_native_case(cfg=cfg,args=args,folder=output/'native',viscosity_form=args.viscosity_form)
            result['native']={'initializer':solo['initializer'],
                              'states':len(solo['times']),
                              'wall_summary':summarise_series(solo['rows']) if solo['rows'] is not None else None}
            result['status']='PASS_NATIVE_SOLVE_WITH_DIAGNOSTICS'
            files,gifs,warns=generate_media(solo,output,args)
        result['figures']=files;result['gifs']=gifs;result['warnings']=warns
    except BaseException as ex:
        result['failure']={'type':type(ex).__name__,'message':str(ex),
                           'traceback':traceback.format_exc()}
        print('UNIFIED SCRIMP ERROR:',type(ex).__name__,str(ex),flush=True)
    (output/'report.json').write_text(json.dumps(result,indent=2,default=str)+'\n',encoding='utf-8')
    try:
        create_html_overview(output,result,result['figures'],result['gifs'])
    except Exception as exc:
        print('HTML overview failed (numerics unaffected):',exc,flush=True)
    print('UNIFIED STATUS:',result['status'],flush=True)
    print('Numerical report:',output/'report.json',flush=True)
    print('Visual review:',output/'index.html',flush=True)
    if result['warnings']:
        print('Visualization warnings:',result['warnings'],flush=True)
    if result['status'].startswith('PASS_'):
        print('NOTE: complete wall force and PETSc TS-stage energy remain OPEN.',flush=True)
    return 0 if result['status'].startswith('PASS_') else 2



# ============================================================================
# 9. UNIFIED THREE-LEVEL TEMPORAL REFINEMENT (same source, no new Python files)
# ============================================================================
# Why this is the NEXT scientific experiment after unified_pfem_v051:
#   * The time-matched FE effort pairing agrees with the discrete port balance
#     to ~5e-9 W AFTER BDF startup for both viscosity representations.
#   * An accepted-state ledger discrepancy of ~1.07 mJ remains and the BE
#     candidate first-step power discrepancy is ~0.695 W.
#   * We must NOT assume that the first internal PETSc TS step actually uses
#     our BE candidate, or that BDF obeys an exact Hamiltonian chain rule.
#   * Holding the mesh and physics fixed while refining dt by two factors of
#     two distinguishes reproducible error trends from a one-off coincidence.
#
# Implementation deliberately invokes THIS SAME Python file as a subprocess
# with explicit child arguments. A single --time-study launch produces a
# campaign folder, three self-contained solver reports, a CSV, a 2-panel PNG,
# and a single index.html that colleagues can open. It does NOT modify the
# physical equations, edit SCRIMP internals, or require extra .py modules.
#
# Each accepted-state quantity is reported as an OBSERVATION. The observed
# halving slopes are not called rigorous time-convergence orders because the
# spatial error is fixed, PETSc startup is not measured at internal stages,
# and an exact time-continuous reference is not available.
# ============================================================================

def temporal_study_steps(final_time: float, base_dt: float) -> list[tuple[str,float,int]]:
    """Three nested, uniform BDF2 grids with a COMMON final physical time.

    No rounding of the requested final time is performed. If T/dt is not an
    integer on the coarse grid, refuse the study rather than compare systems
    that reach different endpoints or silently use a shortened last step.
    """
    if not (np.isfinite(final_time) and np.isfinite(base_dt) and
            final_time>0 and base_dt>0):
        raise ValueError('Time-study final_time and dt must be finite and positive')
    ncoarse=round(final_time/base_dt)
    if ncoarse<4 or not np.isclose(ncoarse*base_dt,final_time,rtol=0,atol=2e-12*max(1.,final_time)):
        raise ValueError('Time-study requires T/dt an integer >=4, same T at each resolution')
    return [(f'dt_{n}steps',base_dt/factor,n)
            for factor,n in ((1,ncoarse),(2,2*ncoarse),(4,4*ncoarse))]


def temporal_study_child_command(args, destination: Path, dt:float) -> list[str]:
    """Replay physical and FE settings exactly, while forcing only BDF/dt.

    All user-defined physical overrides are explicit. Child calls use the
    --compare-pfem and --wall-audit qualified paths, and skip optional GIFs:
    GIF generation would otherwise multiply time/refinement-study runtime.
    Every child still writes its original PNGs, CSVs, JSON and index.html.
    """
    import sys
    command=[sys.executable,str(Path(__file__).resolve()),
        '--compare-pfem','--wall-audit','--no-gifs','--scheme','bdf',
        '--output-dir',str(destination),
        '--physics-preset',args.physics_preset,
        '--mesh-size',repr(args.mesh_size),
        '--degree-h',str(args.degree_h),'--degree-u',str(args.degree_u),
        '--quadrature-order',str(args.quadrature_order),
        '--dt',repr(dt),'--final-time',repr(args.final_time),
        '--points',str(args.points),'--rtol',repr(args.rtol)]
    if args.equilibrium:
        command.append('--equilibrium')
    if args.weak_eh_audit:
        command.append('--weak-eh-audit')
    for key in ('length','width','rho','gravity','nu','tank_mass',
                'tank_inertia','mean_depth','bump_height','initial_spin',
                'force_amplitude','torque_amplitude'):
        value=getattr(args,key)
        if value is not None:
            command.extend(['--'+key.replace('_','-'),repr(value)])
    return command


def temporal_study_metrics(report: dict, level: str, dt: float,
                           number_of_steps: int) -> list[dict]:
    """Extract only actual native report fields; fail if a gate is absent.

    The native report already carries the time-integrated energy ledger,
    after-startup BDF power candidate, mass drift, and wall constraints.
    Do not silently fill missing scientific data with zero or NaN.
    """
    if report.get('status')!='PASS_PFEM_DIRECT_PARITY_AND_WALL_DIAGNOSTICS':
        raise ValueError(f'Temporal level {level} is not qualified: {report.get("status")}')
    if report.get('problems'):
        raise ValueError(f'Temporal level {level} reports problems: {report["problems"]}')
    rows=[]
    for kind in ('direct','pfem'):
        info=report[kind]
        if info['initializer'].get('status')!='PASS':
            raise ValueError(f'No algebraic initializer PASS in {kind} {level}')
        values=info['wall_summary']
        if values.get('states')!=number_of_steps+1:
            raise ValueError(f'Saved-state count inconsistent with dt in {kind} {level}')
        if not np.isclose(values.get('t_final'),number_of_steps*dt,rtol=0,atol=1e-10):
            raise ValueError(f'Saved final time inconsistent with dt in {kind} {level}')
        important=(
            'final_energy_accepted_trap_defect_J',
            'max_abs_energy_accepted_trap_defect_J',
            'max_abs_BDF_candidate_power_residual_after_startup_W',
            'max_abs_BDF_candidate_power_residual_W',
            'max_abs_BDF_candidate_chain_rule_defect_W',
            'max_rel_mass_drift',
            'max_abs_wall_relative_speed_mps',
            'final_hamiltonian_J',
            'final_dissipation_W',
        )
        row={'level':level,'formulation':kind,'dt_s':float(dt),
             'number_of_steps':int(number_of_steps),
             'saved_states':int(values['states']),
             'initialization':'PASS'}
        for key in important:
            value=values.get(key)
            if value is None or not np.isfinite(float(value)):
                raise ValueError(f'Missing/nonfinite metric {key} in {kind} {level}')
            row[key]=float(value)
        rows.append(row)
    # Native parity gates must also succeed for the same mesh and physical case.
    if not all(report['field_parity'][name]['pass'] for name in ('alpha_h','alpha_u')):
        raise ValueError(f'Field parity was not achieved at {level}')
    return rows


def temporal_study_orders(rows:list[dict]) -> list[dict]:
    """Pairwise slopes of |ledger|, labeled OBSERVED and not exact orders."""
    results=[]
    for form in ('direct','pfem'):
        r=sorted([row for row in rows if row['formulation']==form],
                 key=lambda x:x['dt_s'],reverse=True)
        if len(r)!=3:
            raise ValueError('Expected exactly three temporal levels for each formulation')
        for first,second in zip(r[:-1],r[1:]):
            a=abs(first['final_energy_accepted_trap_defect_J'])
            b=abs(second['final_energy_accepted_trap_defect_J'])
            exponent=(float(np.log(a/b)/np.log(first['dt_s']/second['dt_s']))
                      if a>0 and b>0 else None)
            results.append({'formulation':form,
                            'dt_coarse_s':first['dt_s'],
                            'dt_fine_s':second['dt_s'],
                            'ledger_halving_slope_observed_not_exact_order':exponent})
    return results


def temporal_study_outputs(directory:Path, rows:list[dict],
                           orders:list[dict], details:list[dict]) -> None:
    """One comparison figure, CSV and readable HTML linking all native runs."""
    import csv
    import html
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    keys=list(rows[0].keys())
    with (directory/'time_study.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(rows)
    content={'status':'PASS_THREE_LEVEL_NATIVE_TIME_STUDY',
        'derivative_caveat':'Saved-state BE/BDF2 candidates, NOT internal PETSc TS stage derivatives',
        'convergence_caveat':'Fixed FE mesh; observed halving slopes only, not a proven temporal order',
        'wall_caveat':'Hydrostatic/viscous/multiplier terms not yet a certified physical total force',
        'results':rows,'observed_ledger_halving_slopes':orders,'cases':details}
    (directory/'time_study.json').write_text(json.dumps(content,indent=2)+'\n',encoding='utf-8')
    fig,ax=plt.subplots(1,1,figsize=(10,5.5),constrained_layout=True)
    for form in ('direct','pfem'):
        these=sorted([r for r in rows if r['formulation']==form],
                     key=lambda x:x['dt_s'])
        x=np.array([r['dt_s'] for r in these])
        y=np.array([abs(r['final_energy_accepted_trap_defect_J']) for r in these])
        ax.plot(x,y,marker='o',label=form)
    ax.set(xscale='log',yscale='log',xlabel='Accepted BDF time step [s]',
           ylabel='Absolute accepted-state energy ledger at common final time [J]',
           title='Temporal refinement: full energy ledger (fixed spatial mesh)')
    ax.grid(which='both',alpha=.3);ax.legend()
    fig.text(.5,.015,'Observed halving trends, NOT a PETSc TS-stage power identity or formal temporal order',
             ha='center',fontsize=8)
    fig.savefig(directory/'time_study_ledger.png',dpi=150)
    plt.close(fig)
    body=['<!doctype html><html lang="en"><head><meta charset="utf-8">',
          '<meta name="viewport" content="width=device-width, initial-scale=1">',
          '<title>SCRIMP PFEM BDF temporal refinement</title>',
          '<style>body{max-width:1000px;margin:2rem auto;font:16px sans-serif;'
          'line-height:1.55;padding:0 1rem}table{border-collapse:collapse}'
          'td,th{border:1px solid #bbb;padding:.4rem}th{background:#eee}'
          'img{max-width:100%}code{white-space:pre-wrap}</style></head><body>',
          '<h1>Native time-refinement study: direct versus resistive PFEM port</h1>']
    # Keep HTML construction plain; no JS or external data needed for reading.
    body.append('<p><strong>Native pass:</strong> two independent viscosity forms, three nested BDF step sizes. '
                'Both share the same FE mesh and physical parameters.</p>')
    body.append('<p><strong>Interpretation:</strong> saved-state energy ledgers and BDF power candidates, '
                'not native PETSc TS-stage power. The first-step derivative assumes BE and is reported separately. '
                'The complete physical wall reaction remains open.</p>')
    body.append('<img src="time_study_ledger.png" alt="Accepted-state energy ledger vs time step">')
    body.append('<h2>Numerical table</h2><table><tr><th>dt (s)</th><th>Form</th>'
                '<th>Final ledger (mJ)</th><th>Post-start BDF power residual (W)</th>'
                '<th>First-step candidate residual bound (W)</th></tr>')
    for r in sorted(rows,key=lambda a:(-a['dt_s'],a['formulation'])):
        body.append(f'<tr><td>{r["dt_s"]:.6g}</td><td>{html.escape(r["formulation"])}</td>'
                    f'<td>{1e3*r["final_energy_accepted_trap_defect_J"]:.8g}</td>'
                    f'<td>{r["max_abs_BDF_candidate_power_residual_after_startup_W"]:.5g}</td>'
                    f'<td>{r["max_abs_BDF_candidate_power_residual_W"]:.5g}</td></tr>')
    body.append('</table><h2>Observed slopes</h2><p>These are only two ratios per formulation; '
                'spatial error and BDF startup are held fixed, not eliminated.</p><ul>')
    for item in orders:
        exponent=item['ledger_halving_slope_observed_not_exact_order']
        slope=f'{exponent:.3f}' if exponent is not None else 'undefined (zero ledger)'
        body.append(f'<li>{html.escape(item["formulation"])}: '
                    f'{item["dt_coarse_s"]:g} to {item["dt_fine_s"]:g} s: '
                    f'log-halving slope {slope}</li>')
    body.append('</ul><h2>Full native diagnostics</h2><ul>')
    for item in details:
        sub=html.escape(item['level'],quote=True)
        body.append(f'<li><a href="{sub}/index.html">{sub}: native report and plots</a></li>')
    body.append('</ul><p><a href="time_study.csv">Numerical CSV</a> | '
                '<a href="time_study.json">Provenance JSON</a></p>'
                '</body></html>')
    (directory/'index.html').write_text('\n'.join(body),encoding='utf-8')


def run_temporal_study(args)->int:
    """Execute three independent, reproducible native subcases in THIS file."""
    import subprocess
    import traceback
    base=args.output_dir
    if base.exists() and any(base.iterdir()):
        raise ValueError('Time-study output directory is nonempty; choose a fresh path')
    levels=temporal_study_steps(args.final_time,args.dt)
    base.mkdir(parents=True,exist_ok=True)
    all_rows=[];details=[]
    try:
        for level,dt,nsteps in levels:
            directory=base/level
            cmd=temporal_study_child_command(args,directory,dt)
            print(f'TEMPORAL STUDY {level}: dt={dt:.9g}s, n={nsteps}, T={args.final_time:g}s',flush=True)
            completed=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                     text=True,check=False)
            (base/(level+'.log')).write_text(completed.stdout,encoding='utf-8')
            if completed.returncode!=0:
                raise RuntimeError(f'Native subcase {level} failed: rc={completed.returncode}; see {level}.log')
            source=directory/'report.json'
            if not source.exists():
                raise RuntimeError(f'No native report for {level}')
            report=json.loads(source.read_text(encoding='utf-8'))
            all_rows.extend(temporal_study_metrics(report,level,dt,nsteps))
            details.append({'level':level,'dt_s':dt,'number_of_steps':nsteps,
                            'report':str(source.relative_to(base)),
                            'source_sha256':report.get('source',{}).get('sha256','unknown')})
            print(f'  Native level PASS: direct/PFEM, {nsteps} BDF steps',flush=True)
        orders=temporal_study_orders(all_rows)
        temporal_study_outputs(base,all_rows,orders,details)
        for row in all_rows:
            print('TEMPORAL ROW:',row['formulation'],
                  f'dt={row["dt_s"]:g}',
                  f'R_H={row["final_energy_accepted_trap_defect_J"]:.8g} J',
                  f'post-start residual={row["max_abs_BDF_candidate_power_residual_after_startup_W"]:.4g} W',flush=True)
        for entry in orders:
            print('OBSERVED HALVING SLOPE (not a proven order):',entry,flush=True)
        print('TIME STUDY STATUS: PASS_THREE_LEVEL_NATIVE_TIME_STUDY',flush=True)
        print('Review:',base/'index.html',flush=True)
        return 0
    except BaseException as ex:
        (base/'time_study_failure.json').write_text(json.dumps({
            'status':'INCOMPLETE_OR_FAILED','error_type':type(ex).__name__,
            'error_message':str(ex),'traceback':traceback.format_exc(),
            'completed_levels':details},indent=2)+'\n',encoding='utf-8')
        print('TIME STUDY STATUS: INCOMPLETE_OR_FAILED',type(ex).__name__,str(ex),flush=True)
        return 2


# ============================================================================
# 10. POST-PROCESS ALREADY-QUALIFIED TIME-STUDY OUTPUTS (NO SOLVER RE-RUN)
# ============================================================================
# This diagnostic was added AFTER the native three-level v0.5.2 campaign.
# It NEVER changes a solved state or reruns PETSc. It reads only the existing
# time_study.json and each qualified child's fields.npz, which were written
# by the SAME Python file during the original research campaign.
#
# Important scientific limitations:
#   * h and relative_u in fields.npz are sampled on a COMMON plotting grid.
#     Their reported L2 norms are trapezoidal norms of those interpolated
#     samples, NOT exact GetFEM FE-native mass-matrix norms.
#   * Grids are time-NESTED, so compare only states at exactly matching times,
#     never via temporal interpolation.
#   * No exact reference solution exists. log2(D_coarse,mid / D_mid,fine)
#     is an observed difference ratio, NOT a proved convergence order.
#   * Do not infer rates for essentially constant quantities such as P ~ 0:
#     roundoff-level differences can yield meaningless exponents.
#   * Existing native reports, original time_study.json and PNGs are kept
#     untouched. New output names are suffixed _fields.
# ============================================================================


def time_study_field_pair_error(coarse: dict, fine: dict, name: str) -> tuple[float,float]:
    """Final and maximum-in-time discrepancy at EXACT shared saved times.

    This is a POST-PROCESS diagnostic of one pair of already stored trajectories.
    Only spatial fields receive plotting-grid L2 integration. Scalars receive
    absolute discrepancies. The returned quantities retain their physical units.
    """
    tc=np.asarray(coarse['time'],dtype=float).reshape(-1)
    tf=np.asarray(fine['time'],dtype=float).reshape(-1)
    xc=np.asarray(coarse['xi'],dtype=float).reshape(-1)
    xf=np.asarray(fine['xi'],dtype=float).reshape(-1)
    if tc.size<3 or tf.size!=2*(tc.size-1)+1 or np.any(np.diff(tc)<=0) or np.any(np.diff(tf)<=0):
        raise ValueError('Stored temporal grids must be nested, uniform and strictly increasing')
    if not np.allclose(tc,tf[::2],rtol=0,atol=5e-13):
        raise ValueError('Saved times do not coincide; interpolation is intentionally forbidden')
    if xc.shape!=xf.shape or not np.allclose(xc,xf,rtol=0,atol=1e-12):
        raise ValueError('Spatial plotting grids differ: comparison is invalid')
    a=np.asarray(coarse[name],dtype=float)
    b=np.asarray(fine[name],dtype=float)[::2]
    if a.shape!=b.shape or a.shape[0]!=tc.size or not np.all(np.isfinite(a-b)):
        raise ValueError(f'Bad stored state arrays for {name}: {a.shape} versus {b.shape}')
    d=a-b
    if name in ('h','relative_u'):
        if a.ndim!=2 or a.shape[1]!=xc.size:
            raise ValueError(f'Expected sampled spatial profile for {name}')
        # Spatial plotting-grid trapezoid, NOT native FE quadrature.
        values=np.sqrt(np.maximum(0.,np.trapezoid(d*d,xc,axis=1)))
    else:
        if a.ndim!=1:
            raise ValueError(f'Expected scalar time series for {name}')
        values=np.abs(d)
    return float(values[-1]),float(np.max(values))


def analyze_existing_time_study(directory: Path) -> int:
    """Enrich an EXISTING native study with field-difference evidence.

    Run with --analyze-time-study --output-dir EXISTING_DIR. Never launches
    SCRIMP/GetFEM/PETSc; thus it can be tested offline with an extracted ZIP.
    The previously qualified time_study.json is read but never rewritten.
    """
    import csv
    import hashlib
    import html
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    directory=Path(directory)
    master=directory/'time_study.json'
    if not master.is_file():
        raise ValueError(f'No qualified native time_study.json at {master}')
    meta=json.loads(master.read_text(encoding='utf-8'))
    if meta.get('status')!='PASS_THREE_LEVEL_NATIVE_TIME_STUDY':
        raise ValueError('Stored time study did not PASS native qualification')
    cases=sorted(meta.get('cases',[]),key=lambda c:c['dt_s'],reverse=True)
    if len(cases)!=3:
        raise ValueError('Exactly three native time levels are required')
    if len({c.get('source_sha256') for c in cases})!=1:
        raise ValueError('Native child sources differ; cannot treat as a controlled study')
    all_states={}
    for case in cases:
        label=case['level']
        n=case['number_of_steps']
        for form in ('direct','pfem'):
            result_path=directory/label/form/'fields.npz'
            if not result_path.is_file():
                raise ValueError(f'Native stored fields missing: {result_path}')
            with np.load(result_path,allow_pickle=False) as dat:
                state={k:np.asarray(dat[k]).copy() for k in dat.files}
            if state['time'].size!=n+1:
                raise ValueError(f'Saved time count mismatch in {label}/{form}')
            all_states[label,form]=state
    field_labels={
        'h':('Depth h','sampled spatial L2','m sqrt(m)'),
        'relative_u':('Relative speed u','sampled spatial L2','m/s sqrt(m)'),
        'D':('Translation D','absolute value','m'),
        'V':('Tank speed V','absolute value','m/s'),
        'theta':('Yaw theta','absolute value','rad'),
        'omega':('Yaw rate omega','absolute value','rad/s'),
        'Ptheta':('Angular momentum Ptheta','absolute value','kg m2/s'),
        'energy':('Hamiltonian H','absolute value','J'),
    }
    rows=[]
    for form in ('direct','pfem'):
        c,m,f=[all_states[case['level'],form] for case in cases]
        for key,(label,kind,unit) in field_labels.items():
            coarse_final,coarse_max=time_study_field_pair_error(c,m,key)
            fine_final,fine_max=time_study_field_pair_error(m,f,key)
            # A zero difference does not prove an infinite observed order.
            # Roundoff can dominate tiny differences; do not make a claim.
            slope=(float(np.log2(coarse_final/fine_final))
                   if coarse_final>0 and fine_final>0 else None)
            max_slope=(float(np.log2(coarse_max/fine_max))
                       if coarse_max>0 and fine_max>0 else None)
            rows.append(dict(formulation=form,field=key,label=label,
                norm=kind,unit=unit,
                difference_dt2_dt1_final=coarse_final,
                difference_dt1_dt05_final=fine_final,
                observed_final_difference_slope_not_order=slope,
                difference_dt2_dt1_max_shared_times=coarse_max,
                difference_dt1_dt05_max_shared_times=fine_max,
                observed_max_difference_slope_not_order=max_slope))
    if len(rows)!=16:
        raise RuntimeError('Expected exactly eight observables and two formulations')
    # Provenance and all limits are carried into every machine-readable table.
    result={'status':'PASS_OFFLINE_SAMPLED_FIELD_DIFFERENCE_AUDIT',
        'source':'EXISTING NATIVE time_study_v052; this pass did NOT solve PETSc',
        'native_case_source_sha256':cases[0]['source_sha256'],
        'postprocessor_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'norm_caveat':'Sampled xi-grid trapezoidal L2 for h,u; NOT FE-native norms',
        'order_caveat':'Ratios of differences between three fixed-mesh approximations; NOT proven time-convergence orders',
        'time_caveat':'Compared exactly coinciding saved time nodes; NO time interpolation',
        'rows':rows}
    (directory/'time_study_fields.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    with (directory/'time_study_fields.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    # One readable figure: final shared-time differences for each variable.
    # Depth/relative speed and mechanical variables have different units, so
    # plotting dimensionless observed slopes (rather than mixing magnitudes)
    # is intentionally easier to interpret.
    fig,ax=plt.subplots(figsize=(11,6),constrained_layout=True)
    labels=[field_labels[k][0] for k in field_labels]
    xpos=np.arange(len(labels))
    for shift,form in ((-0.09,'direct'),(0.09,'pfem')):
        vals=[next(r for r in rows if r['field']==k and r['formulation']==form)
              ['observed_final_difference_slope_not_order'] for k in field_labels]
        ax.scatter(xpos+shift,vals,label=form,s=40)
    ax.axhline(2.,linestyle='--',linewidth=1,label='Reference slope 2')
    ax.set_xticks(xpos,labels,rotation=25,ha='right')
    ax.set(ylabel='Observed final-time difference ratio (log2); NOT a proven order',
           title='Temporal differences of saved trajectories (fixed spatial mesh)')
    ax.grid(axis='y',alpha=.3);ax.legend()
    fig.savefig(directory/'time_study_fields.png',dpi=170)
    plt.close(fig)
    # Update the existing one-file viewer, idempotently; keep links to all
    # qualified native subcases and source provenance intact.
    page=directory/'index.html'
    if page.is_file():
        body=page.read_text(encoding='utf-8')
        mark='<!-- SAMPLED_FIELD_STUDY_V053 -->'
        if mark not in body:
            fragment=(mark+'<section><h2>Temporal differences of stored trajectories</h2>'
                '<p>Already-qualified native outputs; no additional solver runs. '
                'Fields h and u use sampled-grid L2, NOT native FE mass norms. '
                'These are differences of approximations, NOT exact errors.</p>'
                '<p><a href="time_study_fields.csv">Field comparison CSV</a> | '
                '<a href="time_study_fields.json">Machine-readable caveats and data</a></p>'
                '<img src="time_study_fields.png" alt="Observed time-difference slopes by field">'
                '</section>')
            if '</body>' not in body:
                raise ValueError('Cannot safely extend time-study index.html')
            page.write_text(body.replace('</body>',fragment+'</body>',1),encoding='utf-8')
    print('FIELD STUDY STATUS: PASS_OFFLINE_SAMPLED_FIELD_DIFFERENCE_AUDIT')
    for row in rows:
        if row['formulation']=='direct':
            print('FIELD ROW:',row['field'],
                  f'coarse-medium={row["difference_dt2_dt1_final"]:.8g}',
                  f'medium-fine={row["difference_dt1_dt05_final"]:.8g}',
                  f'observed slope={row["observed_final_difference_slope_not_order"]:.5g}')
    print('Review:',directory/'index.html')
    print('IMPORTANT: no new GetFEM/PETSc run; h/u norms use a plotting grid.')
    return 0



# ============================================================================
# OPTIONAL OFFLINE MECHANICAL EXCHANGE AUDIT -- no new GetFEM/PETSc solves.
#
# Fundamental distinction for our future Euler--Bernoulli interface:
#   (F_external, V) and (M_external, omega) are ALREADY power-conjugate
#   EXTERNAL ports of the entire fluid + rigid-tank pH aggregate.
# Detailed fluid->empty-tank reactions are INTERNAL, not those external ports.
# The reaction audit helps interpret stresses on the shell and verify
# action/reaction, but is NOT a prerequisite to defining the aggregate ports.
#
# The dataset contains the FE-integrated water linear/angular moments, the
# exact saved canonical momenta and rigid-body velocities, and separate
# one-sided FE wall-trace diagnostics. We NEVER add a pressure or viscous
# end-wall proxy to a weak multiplier and call the sum the "total force".
#
# This computes saved-state BE (n=1) / BDF2 (n>=2) derivative CANDIDATES.
# It does not instrument PETSc internal TS stages. Diagnostics are rejected
# for nonuniform time nodes or inconsistent independent FE momenta.
# ============================================================================

def mechanical_exchange_from_saved_native(fields: dict, wall_rows: list[dict], cfg: Physics):
    """Independent accepted-state checks of inferred shell actions.

    In laboratory X, for the empty rigid tank with only prescribed external
    force and fluid contact,
        F_liquid->tank^X = M_T * dV/dt - F_external.
    Independently, total canonical P = M_T V + P_liquid^X, so
        F_liquid->tank^X = -d(P_liquid^X)/dt
    when the TOTAL P equation satisfies P_dot=F_external.

    The latter is action/reaction bookkeeping, not a local wall-traction
    derivation. For the yaw equation, Ptheta=J_T*omega+L_liquid(Z about
    moving centre), Ptheta_dot=-e_theta+M_external, which gives
        M_liquid->tank^Z = -dL_liquid/dt - e_theta.
    The -e_theta term is essential because Ptheta is a CANONICAL moment,
    and cannot be omitted when the centre moves/rotates.

    Integrated physical quantities are independently reconstructed from
    native FE moments saved in fields.npz:
        P_liquid^X = M_fluid*V + cos(theta)*int(rho*a*u)
                     - sin(theta)*omega*int(rho*a*xi),
        L_liquid^Z = omega*int(rho*a*xi^2)
                     - V*sin(theta)*int(rho*a*xi).

    End-face longitudinal stress proxy under the chosen 1-D closure is
        F_end^X = cos(theta) * [ (p_R-p_L) - (tau_R-tau_L) ].
    This is NOT the full wetted tank reaction: lateral and geometric
    terms are unresolved in this 1-D shallow/narrow model. A discrepancy
    F_shell-F_end is recorded, never interpreted as an identified load.
    """
    names=('time','V','omega','theta','P','Ptheta','theta_effort',
           'mass','fluid_first_moment','fluid_yaw_inertia',
           'fluid_relative_momentum')
    for key in names:
        if key not in fields:
            raise ValueError(f'Native mechanical audit needs stored field {key!r}')
    t=np.asarray(fields['time'],dtype=float).reshape(-1)
    if len(t)<3 or len(wall_rows)!=len(t) or np.any(np.diff(t)<=0):
        raise ValueError('Mechanical audit requires >=3 increasing native time nodes')
    h=np.diff(t)
    if not np.allclose(h,h[0],rtol=1e-10,atol=1e-12):
        raise ValueError('Mechanical audit assumes constant time step for BE/BDF2 candidates')
    for i,r in enumerate(wall_rows):
        if not np.isclose(float(r['t']),t[i],atol=1e-12,rtol=0):
            raise ValueError('Wall traces and native FE states are not time-aligned')
    d={k:np.asarray(fields[k],dtype=float).reshape(-1) for k in names if k!='time'}
    if any(v.shape!=t.shape or not np.all(np.isfinite(v)) for v in d.values()):
        raise ValueError('Nonfinite or shape-inconsistent native physical series')
    V,omega,theta=(d[k] for k in ('V','omega','theta'))
    force=cfg.force_amplitude*np.sin(2*np.pi*t)
    torque=cfg.torque_amplitude*np.sin(2*np.pi*t)
    # Two INDEPENDENT ways to construct water momentum, using full-precision
    # GetFEM scalar integrals, not the 12-significant-digit timeseries.csv.
    px_can=d['P']-cfg.tank_mass*V
    px_fe=(d['mass']*V+np.cos(theta)*d['fluid_relative_momentum']
           -np.sin(theta)*omega*d['fluid_first_moment'])
    lz_can=d['Ptheta']-cfg.tank_inertia*omega
    lz_fe=(omega*d['fluid_yaw_inertia']
           -V*np.sin(theta)*d['fluid_first_moment'])
    # Independent algebraic state-gate: otherwise time derivatives of two
    # momenta could agree spuriously despite inconsistent DAE endpoints.
    px_error=np.max(np.abs(px_can-px_fe))
    lz_error=np.max(np.abs(lz_can-lz_fe))
    px_scale=max(1.,np.max(np.abs(px_can)))
    lz_scale=max(1.,np.max(np.abs(lz_can)))
    if px_error>1e-8*px_scale or lz_error>1e-8*lz_scale:
        raise ValueError(f'Native FE/canonical momentum mismatch: {px_error}, {lz_error}')
    def bdf(a):
        out=np.full(a.shape,np.nan)
        for i in range(1,len(a)):
            out[i]=float(bdf2_first_derivative(a,t,i))
        return out
    dV,dom,dp,dpt=bdf(V),bdf(omega),bdf(d['P']),bdf(d['Ptheta'])
    # Empty tank acceleration-based INTERNAL action from liquid; NOT the
    # net external force port seen by a supporting Euler--Bernoulli beam.
    F_shell=cfg.tank_mass*dV-force
    T_shell=cfg.tank_inertia*dom-torque
    # Native FE momentum-based action; -e_theta is the canonical yaw term.
    F_from_fluid=-bdf(px_fe)
    T_from_fluid=-bdf(lz_fe)-d['theta_effort']
    force_closure=F_shell-F_from_fluid
    torque_closure=T_shell-T_from_fluid
    # The finite-width side-wall load is NOT inferred by subtraction:
    # label this explicitly as an UNEXPLAINED difference of two proxies.
    pL=np.asarray([float(r['p_hydro_L_N']) for r in wall_rows])
    pR=np.asarray([float(r['p_hydro_R_N']) for r in wall_rows])
    tauL=np.asarray([float(r['tau_grad_L_N']) for r in wall_rows])
    tauR=np.asarray([float(r['tau_grad_R_N']) for r in wall_rows])
    yweak=np.asarray([float(r['Y_weak_sum_N']) for r in wall_rows])
    F_hydro_end=np.cos(theta)*(pR-pL)
    F_visc_end=-np.cos(theta)*(tauR-tauL)
    F_end=F_hydro_end+F_visc_end
    end_difference=F_shell-F_end
    rows=[]
    for i in range(len(t)):
        item={'t_s':float(t[i]),
              'rate_kind':'unavailable' if i==0 else ('BE candidate' if i==1 else 'BDF2 candidate'),
              'F_external_X_N':float(force[i]),'M_external_Z_Nm':float(torque[i]),
              'V_mps':float(V[i]),'omega_radps':float(omega[i]),
              'fluid_P_X_canonical_kgmps':float(px_can[i]),
              'fluid_P_X_FE_kgmps':float(px_fe[i]),
              'fluid_L_Z_canonical_kgm2ps':float(lz_can[i]),
              'fluid_L_Z_FE_kgm2ps':float(lz_fe[i]),
              'weak_wall_Y_sum_N_not_a_total_force':float(yweak[i]),
              'end_hydro_X_N_only':float(F_hydro_end[i]),
              'end_visc_X_N_only':float(F_visc_end[i]),
              'end_pressure_visc_X_N_INCOMPLETE':float(F_end[i])}
        if i:
            item.update({
                'F_fluid_on_empty_tank_from_accel_X_N':float(F_shell[i]),
                'F_fluid_on_empty_tank_from_liquid_momentum_X_N':float(F_from_fluid[i]),
                'M_fluid_on_empty_tank_from_accel_Z_Nm':float(T_shell[i]),
                'M_fluid_on_empty_tank_from_liquid_angular_Z_Nm':float(T_from_fluid[i]),
                'F_action_reaction_BDF_closure_N':float(force_closure[i]),
                'M_action_reaction_BDF_closure_Nm':float(torque_closure[i]),
                'F_end_proxy_minus_inferred_X_N_UNRESOLVED':float(F_end[i]-F_shell[i]),
                'P_internal_liquid_to_shell_candidate_W':float(F_shell[i]*V[i]+T_shell[i]*omega[i]),
                'P_aggregate_EXTERNAL_port_W':float(force[i]*V[i]+torque[i]*omega[i]),
                'P_BDF_total_linear_balance_residual_N':float(dp[i]-force[i]),
                'M_BDF_canonical_balance_residual_Nm':float(dpt[i]+d['theta_effort'][i]-torque[i]),
                })
        else:
            item.update({key:None for key in (
                'F_fluid_on_empty_tank_from_accel_X_N',
                'F_fluid_on_empty_tank_from_liquid_momentum_X_N',
                'M_fluid_on_empty_tank_from_accel_Z_Nm',
                'M_fluid_on_empty_tank_from_liquid_angular_Z_Nm',
                'F_action_reaction_BDF_closure_N','M_action_reaction_BDF_closure_Nm',
                'F_end_proxy_minus_inferred_X_N_UNRESOLVED',
                'P_internal_liquid_to_shell_candidate_W',
                'P_aggregate_EXTERNAL_port_W',
                'P_BDF_total_linear_balance_residual_N',
                'M_BDF_canonical_balance_residual_Nm',
            )})
        rows.append(item)
    if not np.all(np.isfinite(F_shell[2:])) or not np.all(np.isfinite(T_shell[2:])):
        raise ValueError('Nonfinite reconstructed body actions')
    def mm(a):return float(np.max(np.abs(a[2:])))
    summary={
        'states':len(t),'dt_s':float(h[0]),'t_final_s':float(t[-1]),
        'max_FE_vs_canonical_fluid_P_X_kgmps':float(px_error),
        'max_FE_vs_canonical_fluid_L_Z_kgm2ps':float(lz_error),
        'max_BDF2_action_reaction_force_closure_N':mm(force_closure),
        'max_BDF2_action_reaction_torque_closure_Nm':mm(torque_closure),
        'max_abs_inferred_fluid_to_shell_force_X_N':mm(F_shell),
        'max_abs_inferred_fluid_to_shell_torque_Z_Nm':mm(T_shell),
        'max_abs_INCOMPLETE_end_force_X_N':mm(F_end),
        'max_abs_difference_end_proxy_vs_shell_action_N_NOT_SIDES':mm(end_difference),
        'final_F_fluid_to_shell_from_acceleration_X_N':float(F_shell[-1]),
        'final_F_pressure_visc_end_proxy_X_N_INCOMPLETE':float(F_end[-1]),
        'final_M_fluid_to_shell_from_acceleration_Z_Nm':float(T_shell[-1]),
        'first_step_BDF_candidate_force_closure_N':float(force_closure[1]),
        'first_step_BDF_candidate_torque_closure_Nm':float(torque_closure[1]),
    }
    # We gate only exact-state FE moments and post-startup canonical action
    # bookkeeping. We emphatically DO NOT gate the incomplete end stresses.
    if mm(force_closure)>1e-6*max(1.,mm(F_shell)):
        raise ValueError('BDF2 fluid/shell linear action bookkeeping failed')
    if mm(torque_closure)>1e-6*max(1.,mm(T_shell)):
        raise ValueError('BDF2 fluid/shell yaw action bookkeeping failed')
    return rows,summary


def analyze_existing_mechanical_exchange(directory: Path) -> int:
    """Audit all six ALREADY-QUALIFIED native trajectories without PETSc.

    Nothing in the published time_study.json, its native subdirectories or
    physical source is overwritten. New files are additive and idempotent.
    Use --analyze-mechanical-exchange --output-dir EXISTING_STUDY.
    """
    import csv
    import html
    import hashlib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    directory=Path(directory)
    manifest=directory/'time_study.json'
    if not manifest.is_file():
        raise ValueError(f'Existing qualified time-study manifest missing: {manifest}')
    meta=json.loads(manifest.read_text(encoding='utf-8'))
    if meta.get('status')!='PASS_THREE_LEVEL_NATIVE_TIME_STUDY':
        raise ValueError('Mechanical exchange audit requires a PASS native time study')
    cases=sorted(meta.get('cases',[]),key=lambda c:c['dt_s'],reverse=True)
    if len(cases)!=3 or len({c.get('source_sha256') for c in cases})!=1:
        raise ValueError('Mechanical exchange audit requires 3 identically sourced native levels')
    all_rows=[];all_summaries=[];plot_data={}
    for case in cases:
        level=case['level']
        for form in ('direct','pfem'):
            sub=directory/level/form
            with np.load(sub/'fields.npz',allow_pickle=False) as archive:
                fields={key:np.asarray(archive[key]).copy() for key in archive.files}
            cfg=Physics(**json.loads((sub/'parameters.json').read_text(encoding='utf-8')))
            cfg.validate()
            with (sub/'wall_energy_native.csv').open(newline='',encoding='utf-8') as f:
                trace=list(csv.DictReader(f))
            rows,summary=mechanical_exchange_from_saved_native(fields,trace,cfg)
            summary.update({'level':level,'formulation':form,
                            'native_source_sha256':case['source_sha256']})
            for row in rows:
                all_rows.append({'level':level,'formulation':form,**row})
            all_summaries.append(summary)
            plot_data[level,form]=rows
    # Agreement of the two independently solved viscosity formulations is
    # a useful *additional* gate, not implied by the canonical bookkeeping.
    for case in cases:
        name=case['level']
        dr,pr=plot_data[name,'direct'],plot_data[name,'pfem']
        if len(dr)!=len(pr):
            raise ValueError('Direct/PFEM mechanical action series have differing lengths')
        for a,b in zip(dr[2:],pr[2:]):
            for key in ('F_fluid_on_empty_tank_from_accel_X_N',
                        'M_fluid_on_empty_tank_from_accel_Z_Nm'):
                if abs(a[key]-b[key])>1e-7*max(1.,abs(a[key]),abs(b[key])):
                    raise ValueError(f'Mechanical-action direct/PFEM parity failed for {key}')
    output={
        'status':'PASS_OFFLINE_BDF_MECHANICAL_EXCHANGE_BOOKKEEPING',
        'evidence':'Six PREVIOUSLY completed native runs; no new solver invocation',
        'native_research_source_sha256':cases[0]['source_sha256'],
        'postprocessor_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'scope':'Only reduced 1-D liquid + empty rigid tank; no beam or real aircraft',
        'derivative_caveat':'Saved-state BE/BDF2 CANDIDATES. Not PETSc internal TS-stage derivatives.',
        'physical_force_caveat':'Empty-shell actions inferred by rigid accelerations and canonical global balances; NOT independently reconstructed from wetted boundary stress.',
        'end_faces_caveat':'Pressure/normal viscosity at two axial ends give INCOMPLETE force proxy: transverse/lateral and moving-frame terms unaccounted; difference IS NOT measured side-wall force.',
        'weak_multiplier_caveat':'Y_L+Y_R enforces relative wall speed; it is NOT automatically a hydrostatic wall force nor a certified total load.',
        'port_caveat':'The external aggregate pH interconnection ports are (F_external,V) and (M_external,omega); fluid-to-empty-shell reaction is an INTERNAL quantity.',
        'summary':all_summaries,
    }
    (directory/'mechanical_exchange_summary.json').write_text(
        json.dumps(output,indent=2)+'\n',encoding='utf-8')
    keys=list(all_rows[0].keys())
    with (directory/'mechanical_exchange_native_reanalysis.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(all_rows)
    fine=cases[-1]['level']
    dr=plot_data[fine,'direct'];pr=plot_data[fine,'pfem']
    def col(data,key):
        return np.array([np.nan if item[key] is None else float(item[key]) for item in data])
    t=col(dr,'t_s')
    fig,ax=plt.subplots(figsize=(11,6),constrained_layout=True)
    ax.plot(t[1:],col(dr,'F_fluid_on_empty_tank_from_accel_X_N')[1:],
            label='Fluid on empty tank: rigid acceleration inference (direct)',linewidth=2)
    ax.plot(t[1:],col(pr,'F_fluid_on_empty_tank_from_accel_X_N')[1:],
            linestyle='--',label='Same inference (PFEM)')
    ax.plot(t,col(dr,'end_hydro_X_N_only'),label='Hydrostatic: two end faces only')
    ax.plot(t,col(dr,'end_visc_X_N_only'),label='Viscous: two end faces only')
    ax.plot(t,col(dr,'end_pressure_visc_X_N_INCOMPLETE'),
            linestyle=':',label='End-face sum, INCOMPLETE')
    ax.set(title='Mechanical action: inferred shell load vs incomplete end-face stresses',
           xlabel='Native saved time [s]',ylabel='Laboratory-X generalized force [N]')
    ax.grid(alpha=.3);ax.legend(fontsize=8,loc='best')
    fname='mechanical_exchange_force_not_complete_wall.png'
    fig.savefig(directory/fname,dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(11,5.7),constrained_layout=True)
    ax.plot(t[1:],col(dr,'M_fluid_on_empty_tank_from_accel_Z_Nm')[1:],
            label='Yaw action from rigid angular acceleration',linewidth=2)
    ax.plot(t[1:],col(dr,'M_fluid_on_empty_tank_from_liquid_angular_Z_Nm')[1:],
            linestyle='--',label='Independent fluid angular moment + canonical co-energy')
    ax.plot(t[1:],col(pr,'M_fluid_on_empty_tank_from_accel_Z_Nm')[1:],
            linestyle=':',label='PFEM acceleration inference')
    ax.set(title='Yaw action/reaction bookkeeping, not an independently measured wall torque',
           xlabel='Native saved time [s]',ylabel='Yaw moment [N m]')
    ax.grid(alpha=.3);ax.legend(fontsize=8,loc='best')
    tname='mechanical_exchange_yaw_bookkeeping.png'
    fig.savefig(directory/tname,dpi=160);plt.close(fig)
    # Add one review section to the SAME top-level HTML (no extra document).
    page=directory/'index.html'
    if page.is_file():
        old=page.read_text(encoding='utf-8')
        mark='<!-- MECHANICAL_EXCHANGE_AUDIT_V054 -->'
        if mark not in old:
            fragment=(mark+'<section><h2>Mechanical exchange / wall-force qualification</h2>'
              '<p>Already-qualified native field histories; this offline pass DOES NOT solve PETSc. '
              'Liquid-to-empty-shell actions are inferred from acceleration and verified against full fluid momentum, '
              'whereas the pressure/viscous longitudinal end-face expressions are INCOMPLETE. '
              'The difference does not identify a lateral-wall force.</p>'
              '<p><strong>External power ports of the combined fluid+tank model:</strong> '
              '(F, V) and (M, omega). Wall reactions are internal and distinct.</p>'
              '<p><a href="mechanical_exchange_native_reanalysis.csv">Saved-state force and torque CSV</a> | '
              '<a href="mechanical_exchange_summary.json">Machine-readable qualification and caveats</a></p>'
              f'<img src="{html.escape(fname)}" alt="Inferred shell force against incomplete end-face terms">'
              f'<img src="{html.escape(tname)}" alt="Inferred yaw action and independent canonical balance">'
              '</section>')
            if '</body>' not in old:
                raise ValueError('Cannot safely extend existing native study HTML')
            page.write_text(old.replace('</body>',fragment+'</body>',1),encoding='utf-8')
    print('MECHANICAL EXCHANGE STATUS: PASS_OFFLINE_BDF_MECHANICAL_EXCHANGE_BOOKKEEPING')
    for summary in all_summaries:
        if summary['formulation']=='direct':
            print('MECHANICAL LEVEL:',summary['level'],
                  'BDF2 F closure',f"{summary['max_BDF2_action_reaction_force_closure_N']:.3e}",
                  'BDF2 M closure',f"{summary['max_BDF2_action_reaction_torque_closure_Nm']:.3e}",
                  'final shell F',f"{summary['final_F_fluid_to_shell_from_acceleration_X_N']:.6g}",
                  'final end-face proxy',f"{summary['final_F_pressure_visc_end_proxy_X_N_INCOMPLETE']:.6g}")
    print('Review:',directory/'index.html')
    print('CAUTION: these are BDF saved-node reconstructions; full wetted-boundary traction is UNQUALIFIED.')
    return 0

def unified_self_test():
    """Self-contained, no SCRIMP/PETSc/GetFEM runtime required.

    Tests generic algebra and the important scientific sign conventions.
    They do NOT claim a native solver run has succeeded.
    """
    self_test()  # Original analytic reduced-Hamiltonian and parabola tests.
    cfg=Physics();cfg.validate()
    assert AIRCRAFT_CANDIDATE['nu']<cfg.nu
    aircraft=Physics(**AIRCRAFT_CANDIDATE);aircraft.validate()
    assert abs(aircraft.length*aircraft.width*aircraft.mean_depth*aircraft.rho-640)<1e-12
    x=np.linspace(-1.,1.,801);h=1.5+0.1*x
    f=3*x**2-0.1; e=4*cfg.rho*cfg.nu*h*f
    diss=np.trapezoid(e*f,x)
    assert diss>=0 and np.isclose(diss,np.trapezoid(4*cfg.rho*cfg.nu*h*f**2,x))
    assert np.isclose(np.trapezoid(e*f,x)+np.trapezoid(-e*f,x),0,atol=1e-12)
    assert np.allclose(trap_cumulative(np.array([0.,.5,1.]),np.array([1.,2.,3.])),[0.,.75,2.])
    t=np.arange(5.)*.1;q=np.array([ti**2 for ti in t])
    assert np.isclose(bdf2_first_derivative(q,t,2),2*t[2],atol=1e-12)
    assert np.isclose(bdf2_first_derivative(q,t,4),2*t[4],atol=1e-12)
    print('[OK] Nonnegative dissipative constitutive law and signed exchange')
    print('[OK] Actual-aircraft proposed parameter validation; 640-kg nominal fill')
    # Native FE product quadrature is independently tested on polynomial
    # factors using the same API as GetFEM's compute_interpolate_on.
    class _PolynomialGF:
        @staticmethod
        def compute_interpolate_on(fem,coeff,pts):
            return np.polynomial.polynomial.polyval(pts[0],np.asarray(coeff))
    polyquad=integrated_fe_product(_PolynomialGF(),
        ((object(),[0,0,1]),(object(),[0,0,1])),[0,.25,.7,1.],nquad=8)
    assert np.isclose(polyquad,0.2,rtol=0,atol=2e-15),polyquad
    # The algebraic energy gradient must use the section-weighted pairing;
    # this synthetic integral checks the degree-6 product explicitly.
    alpha_q_rate=integrated_fe_product(_PolynomialGF(),
        ((object(),[1,2]),(object(),[0,1]),(object(),[1,0,1])),
        [0,.5,1.],nquad=8)
    # (1+2x)*x*(1+x^2)=x+2x^2+x^3+2x^4.
    assert np.isclose(alpha_q_rate,.5+2/3+1/4+2/5,atol=2e-15)
    # Regression against the actual v0.4 diagnostic defect: the current
    # effort must be selected by the SAME time index as the BDF rate,
    # never inherited from the final iteration of the state-export loop.
    fake_history=[{'e_h':np.array([1.,2.]),'e_u':np.array([4.])},
                  {'e_h':np.array([7.,8.]),'e_u':np.array([5.])},
                  {'e_h':np.array([11.,12.]),'e_u':np.array([6.])}]
    eh1,eu1=saved_efforts_for_power(fake_history,1)
    assert np.array_equal(eh1,[7.,8.]) and np.array_equal(eu1,[5.])
    assert not np.array_equal(eh1,fake_history[-1]['e_h'])
    try:
        saved_efforts_for_power(fake_history,3)
    except IndexError:
        pass
    else:
        raise AssertionError('Power audit must reject missing saved-state index')
    # Guard the ACTUAL native call site as well as the history accessor.
    # The first v0.5 release passed the accessor test but still called
    # integrated_alpha_eh_x(..., e, ...) with an UNDEFINED name. Checking
    # the caller's bytecode detects that regression before a PETSc solve.
    import ast
    import inspect
    import textwrap
    native_tree = ast.parse(textwrap.dedent(inspect.getsource(native_energy_and_walls)))
    gradient_calls = [node for node in ast.walk(native_tree)
                      if isinstance(node, ast.Call)
                      and isinstance(node.func, ast.Name)
                      and node.func.id == 'integrated_alpha_eh_x']
    assert len(gradient_calls) == 1, 'Expected one native e_h-gradient diagnostic call'
    argument = gradient_calls[0].args[4]
    assert isinstance(argument, ast.Name) and argument.id == 'eh_now', (
        'The e_h gradient MUST use time-matched e_h from saved_efforts_for_power'
    )
    assert 'e' not in native_energy_and_walls.__code__.co_names, (
        'Undefined bare e in native_energy_and_walls (previous v0.5 NameError)'
    )
    print('[OK] Regression: BDF power uses time-matched FE Hamiltonian efforts')
    print('[OK] Regression: native wall-gradient call uses indexed e_h, not undefined e')
    print('[OK] Trapezoidal work and exact quadratic BDF candidate derivative')
    print('[OK] Native FE pairing Gauss quadrature on polynomial products')
    # The native volume operator is stateful by design, but must be
    # assembled against the current GetFEM model state at EVERY call.
    class _TestGetFEMModel:
        def __init__(self):
            self.values={name: np.array([float(i+1)]) for i, name in
                         enumerate(('alpha_h','alpha_u','P','D','Ptheta',
                                    'theta','e_h','e_u'))}
            self.active=2.0
        def variable(self, name):
            return self.values[name]
    class _TestGetFEM:
        @staticmethod
        def asm(mode, im, rank, expr, region, model):
            assert (mode, im, rank, expr, region)==(
                'generic','mock-im',0,'test-energy',1)
            return np.array([model.active])
    fake_model=_TestGetFEMModel()
    snap=native_fe_state_snapshot(fake_model)
    assert tuple(snap)==('alpha_h','alpha_u','P','D','Ptheta','theta',
                         'e_h','e_u')
    fake_model.values['e_h'][0]=99.0
    assert snap['e_h'][0]==7.0, 'Co-state snapshot must not alias the live FE storage'
    assert native_current_volume(_TestGetFEM,'mock-im',fake_model,'test-energy')==2.0
    fake_model.active=3.0
    assert native_current_volume(_TestGetFEM,'mock-im',fake_model,'test-energy')==3.0
    print('[OK] Native FE state snapshots are copied; GetFEM volume sees the active state')
    # New spatial weak-moment quadrature: for x in [0,L], centred xi=x-L/2.
    # On a symmetric interval, int xi*(a + b*xi) dxi = b*L**3/12.
    # The quadratic coefficient product is obtained from the SAME GetFEM
    # interpolation abstraction used in production, not sample-grid traps.
    L=2.0
    cm=integrated_fe_product(_PolynomialGF(),((object(),[1.,2.]),),
        [0.,.31,.84,1.25,2.],coordinate_power=1,coordinate_center=L/2)
    assert np.isclose(cm,4./3.,atol=2e-15),cm
    try:
        integrated_fe_product(_PolynomialGF(),((object(),[1.]),),
            [0.,1.],coordinate_power=2)
    except ValueError:
        pass
    else: raise AssertionError('Reject unsupported nonlinear test weights')
    # Independent sign test for a NONTRIVIAL weak residual with Y_L != Y_R.
    # phi=xi evaluates (-L/2)Y_L+(L/2)Y_R, while phi=1 sees Y_L+Y_R.
    # For L=2, choosing qdot_xi=3, e_h_xi=-2, resistive=4,
    # Y_L=1 and Y_R=4 gives bulk=5, boundary=3 -> residual=2 N*m.
    lin=weak_longitudinal_moment_balance(3.,-2.,4.,1.,4.,
        length=2.,test='linear')
    assert lin['bulk']==5. and lin['wall']==3. and lin['residual']==2.
    cons=weak_longitudinal_moment_balance(3.,-2.,100.,1.,4.,
        length=2.,test='constant')
    assert cons['bulk']==1. and cons['wall']==5. and cons['residual']==-4.
    for corrupted in (float('nan'),float('inf')):
        try: weak_longitudinal_moment_balance(1.,1.,1.,corrupted,0.,
                                               length=2.,test='linear')
        except ValueError: pass
        else: raise AssertionError('Reject invalid wall moment')
    assert len(visualize_weak_momentum_tests.__code__.co_varnames)>0
    print('[OK] Two signed weak CG momentum tests phi=1, xi: native FE quadrature, stress sign, wall moment')
    # Temporal study plan tests do not invoke the native solver.
    grid=temporal_study_steps(.04,.002)
    assert [n for _,_,n in grid]==[20,40,80]
    assert np.allclose([dt for _,dt,_ in grid],[.002,.001,.0005])
    try:
        temporal_study_steps(.041,.002)
    except ValueError:
        pass
    else:
        raise AssertionError('Reject non-common final times in temporal campaign')
    sample=[{'formulation':k,'dt_s':dt,
             'final_energy_accepted_trap_defect_J':dt} for k in ('direct','pfem')
            for dt in (.002,.001,.0005)]
    assert all(abs(entry['ledger_halving_slope_observed_not_exact_order']-1)<1e-12
               for entry in temporal_study_orders(sample))
    # Simple quadratic data nested 3:5 time steps, scalar absolute error.
    # A previous bug compared mismatched saved times and could report bogus
    # temporal orders even when each native solve was independently valid.
    t0=np.array([0.,.5,1.]);t1=np.linspace(0,1,5)
    x=np.array([-1.,0.,1.])
    a={'time':t0,'xi':x,'D':np.array([0.,.5,1.])}
    b={'time':t1,'xi':x,'D':np.array([0.,.25,.5,.75,1.01])}
    end,_=time_study_field_pair_error(a,b,'D')
    assert np.isclose(end,.01)
    b['time'][2]+=.0001
    try: time_study_field_pair_error(a,b,'D')
    except ValueError: pass
    else: raise AssertionError('Reject nonnested saved time grids')
    # Mechanical bookkeeping: test a synthetic exact quadratic motion on
    # uniform nodes, with independently consistent FE/canonical water moments.
    # Neither a physical wall stress closure nor a GetFEM native run is claimed.
    tc=np.linspace(0.,.04,5); tiny=Physics(force_amplitude=0.,torque_amplitude=0.)
    Vc=.03+tc*tc; oc=.2-.04*tc*tc; theta_c=.2*tc
    mc=3000*np.ones_like(tc)
    Jf=100*np.ones_like(tc); Ic=4000*np.ones_like(tc)
    xmom=mc*Vc; Lmom=Ic*oc
    fake={'time':tc,'V':Vc,'omega':oc,'theta':theta_c,
          'P':tiny.tank_mass*Vc+xmom,
          'Ptheta':tiny.tank_inertia*oc+Lmom,
          'theta_effort':np.zeros_like(tc),
          'mass':mc,'fluid_first_moment':np.zeros_like(tc),
          'fluid_yaw_inertia':Jf,
          'fluid_relative_momentum':(xmom-mc*Vc)/np.cos(theta_c)}
    # Adjust the physical moment so that I_f omega is the exact fluid
    # angular momentum. No hidden hand-tuned action/reaction cancellation.
    fake['fluid_yaw_inertia']=Ic*np.ones_like(tc)
    walls=[{'t':str(tt),'p_hydro_L_N':'1','p_hydro_R_N':'2',
            'tau_grad_L_N':'0','tau_grad_R_N':'0',
            'Y_weak_sum_N':'0'} for tt in tc]
    try:
        mechanical_exchange_from_saved_native(fake,walls,tiny)
    except ValueError as exc:
        # Synthetic fluid momentum does NOT obey the true dynamic global
        # equations with zero forcing; the gate must detect that mismatch.
        assert 'bookkeeping failed' in str(exc),str(exc)
    else:
        raise AssertionError('Reject synthetic momentum that violates external force/torque balances')
    # A true static closed case has independent zero total P-dot and
    # vanishing canonical e_theta; both shell balance gates must PASS.
    fake['V']=np.full_like(tc,.03)
    fake['omega']=np.full_like(tc,.2)
    fake['P']=tiny.tank_mass*fake['V']+mc*fake['V']
    fake['Ptheta']=tiny.tank_inertia*fake['omega']+Ic*fake['omega']
    series,physical=mechanical_exchange_from_saved_native(fake,walls,tiny)
    assert len(series)==5 and physical['max_BDF2_action_reaction_force_closure_N']<1e-9
    assert physical['max_BDF2_action_reaction_torque_closure_Nm']<1e-9
    walls[2]['t']='0.012'
    try: mechanical_exchange_from_saved_native(fake,walls,tiny)
    except ValueError as exc: assert 'time-aligned' in str(exc)
    else: raise AssertionError('Reject mismatched saved-state FE wall traces')
    print('[OK] Mechanical actions: FE momentum reconstruction, BDF2 closure, and time alignment')
    # Presentation-only regression: the P1-A HTML extraction must not
    # change markup bytes, escaping, title ordering or filenames.
    # Deliberately use characters needing HTML escaping in the fixture.
    import tempfile
    with tempfile.TemporaryDirectory() as html_temp:
        html_folder = Path(html_temp)
        create_html_overview(
            html_folder,
            {'status': 'PASS<&>',
             'scientific_limitations': ['A<B & C', 'Unqualified wall force']},
            ['01_fluid_profiles.png', '11_weak_momentum_constant_and_linear.png'],
            ['03_wall_contributions_native.gif'],
        )
        html_bytes = (html_folder / 'index.html').read_bytes()
        assert hashlib.sha256(html_bytes).hexdigest() == (
            '8692b636da6b503834882fe277a2903f068ee8e3bb8eb3b10da664c7d496f532'
        ), 'HTML layout, markup or escaping changed'
    print('[OK] Existing-output sampled field comparison uses exactly shared time nodes')
    print('[OK] 3-level BDF study planning and observed-halving calculation')
    print('PASS_UNIFIED_OFFLINE_SELF_TESTS (NOT native GetFEM/PETSc)')


def main(argv: list[str]|None=None) -> int:
    """Everything needed for the colleagues is in THIS one Python file."""
    ap=argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('--self-test',action='store_true',help='Offline Hamiltonian/port/candidate-rate checks; no SCRIMP import')
    ap.add_argument('--output-dir',type=Path,
                    default=Path('sandbox/outputs/swe_moving_tank/unified_pfem_pilot'))
    ap.add_argument('--physics-preset',choices=('research','aircraft'),default='research',
                    help='Aircraft preset is a CONFERENCE PROPOSAL, not validated physical aircraft')
    ap.add_argument('--viscosity-form',choices=('direct','pfem'),default='direct',
                    help='Direct is the historic model; PFEM is an explicit algebraic (f_r,e_r) port')
    ap.add_argument('--compare-pfem',action='store_true',help='Run independent direct and PFEM models with native parity gates')
    ap.add_argument('--time-study',action='store_true',
                    help='Run 3 BDF direct/PFEM comparisons (dt, dt/2, dt/4) in THIS source; one HTML summary')
    ap.add_argument('--analyze-time-study',action='store_true',
                    help='Analyze 3 existing native time-study subdirectories, NO new GetFEM/PETSc solves')
    ap.add_argument('--analyze-mechanical-exchange',action='store_true',
                    help='Audit EXISTING native 3-level time-study wall/momentum data; no new solver runs')
    ap.add_argument('--wall-audit',action='store_true',help='Use GetFEM FE traces and reconstruct independent force/energy diagnostics')
    ap.add_argument('--no-gifs',action='store_true',help='Disable GIF creation (PNG, CSV, NPZ and HTML remain)')
    ap.add_argument('--gif-frames',type=int,default=48,help='Maximum number of actual accepted solver states included in each GIF')
    ap.add_argument('--gif-fps',type=int,default=8,help='Frame rate (GIF visual speed, not physical time integration)')
    ap.add_argument('--mesh-size',type=float,default=.1)
    ap.add_argument('--degree-h',type=int,default=2)
    ap.add_argument('--degree-u',type=int,default=2)
    ap.add_argument('--quadrature-order',type=int,default=9)
    ap.add_argument('--dt',type=float,default=.002)
    ap.add_argument('--final-time',type=float,default=.04)
    ap.add_argument('--scheme',choices=('bdf','cn','theta_endpoint','theta_midpoint'),default='bdf')
    ap.add_argument('--equilibrium',action='store_true')
    ap.add_argument('--pseudo-init',action='store_true',help='Unqualified pseudo-time initializer; avoid for validation')
    ap.add_argument('--weak-eh-audit',action='store_true',help='Legacy optional GetFEM e_h weak test (requires tank_weak_eh.py in sandbox)')
    ap.add_argument('--points',type=int,default=121,help='Spatial plotting sample count (never used as FE quadrature)')
    ap.add_argument('--rtol',type=float,default=2e-6,help='Parity relative tolerance')
    ap.add_argument('--overwrite',action='store_true',help='Legacy spelling; reuse of output directory deliberately refused')
    # Every physical default is from Physics unless the aircraft preset is selected.
    # A --nu override applies equally to both independent compared solvers.
    for key in ('length','width','rho','gravity','nu','tank_mass','tank_inertia',
                'mean_depth','bump_height','initial_spin','force_amplitude','torque_amplitude'):
        ap.add_argument('--'+key.replace('_','-'),type=float,default=None,
                        help='Optional physical parameter override; see Physics defaults and aircraft preset')
    # Historical familiar short flags are aliases, preserving old pilot commands.
    ap.add_argument('--force',type=float,default=None,dest='force_amplitude')
    ap.add_argument('--torque',type=float,default=None,dest='torque_amplitude')
    args=ap.parse_args(argv)
    if args.self_test:
        unified_self_test();return 0
    if args.analyze_mechanical_exchange:
        if args.analyze_time_study or args.time_study or args.compare_pfem:
            ap.error('--analyze-mechanical-exchange only reads existing native study data')
        return analyze_existing_mechanical_exchange(args.output_dir)
    if args.analyze_time_study:
        if args.time_study or args.compare_pfem:
            ap.error('--analyze-time-study only post-processes existing output; do not combine with solver flags')
        return analyze_existing_time_study(args.output_dir)
    try:
        validate_fe_degrees(args.degree_h,args.degree_u)
        validate_quadrature_order(args.quadrature_order)
        if args.dt<=0 or args.final_time<=0 or args.mesh_size<=0 or args.points<7:
            raise ValueError('Require mesh_size, dt and final_time positive, points>=7')
        if args.gif_frames<2 or args.gif_fps<1:
            raise ValueError('GIF frames and fps must be positive')
        if args.compare_pfem and args.pseudo_init:
            raise ValueError('PFEM parity qualification requires native algebraic DAE initialization, not --pseudo-init')
        if args.time_study:
            if args.scheme!='bdf' or args.pseudo_init:
                raise ValueError('--time-study requires native BDF and algebraic initialization')
            temporal_study_steps(args.final_time,args.dt)
            return run_temporal_study(args)
        if args.compare_pfem and (args.degree_h!=2 or args.degree_u!=2 or args.quadrature_order!=9):
            print('WARNING: only CG2/CG2--DG1 Q9 was physically qualified previously.',flush=True)
        if args.scheme!='bdf' and (args.wall_audit or args.compare_pfem):
            print('WARNING: saved-state BDF derivative reconstruction disabled outside BDF.',flush=True)
        return run_unified(args)
    except (ValueError,RuntimeError) as exc:
        ap.error(str(exc))


if __name__ == '__main__':
    raise SystemExit(main())
