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
  resistive_port: f_r=Grad(e_u), e_r=4*rho*nu*alpha_h*f_r,
                  with an explicit DG1 resistive port.
Both versions use the Partitioned Finite Element Method (PFEM) for
the mixed port-Hamiltonian spatial discretization.
The resistive port power pairing is dissipative. No second normal viscous wall-flux
brick is inserted; wall multipliers are NOT a complete physical shell force.

Usage inside the SCRIMP research Docker (from /work)
----------------------------------------------------
  python sandbox/swe_moving_tank_scrimp.py --compare-viscosity-forms --wall-audit \
      --scheme bdf --mesh-size 0.1 --degree-h 2 --degree-u 2 \
      --quadrature-order 9 --nu 0.001 --dt 0.002 --final-time 0.04 \
      --output-dir sandbox/outputs/swe_moving_tank/native_reference

  python sandbox/swe_moving_tank_tests.py --self-test
  python sandbox/swe_moving_tank_tests.py --check-output sandbox/outputs/swe_moving_tank/native_reference
  python sandbox/swe_moving_tank_media.py --output-dir sandbox/outputs/swe_moving_tank/native_reference

The numerical solver saves actual accepted PETSc state vectors, sampled
spatial fields, GetFEM-native integrals, CSV and JSON diagnostics. Figures,
GIFs and HTML are generated from the saved evidence independently.
The historical direct/resistive-port comparison was native-qualified through P1-D3.
All solver diagnostics and scientific limitations use English; figure labels,
GIF captions and HTML narration are maintained in swe_moving_tank_media.py.
Presentation-language changes never alter the native numerical evidence.

Critical interpretation limits
------------------------------
* The FIRST saved-state derivative is a backward endpoint chord, NOT the
  actual BDF2 startup rate: PETSc internally takes a BE half-stage then
  BDF2 to the first accepted endpoint. Later saved-state derivatives
  use variable-step BDF2 weights. Neither is directly a PETSc TS stage
  measurement. The chord must NOT be interpreted as a power-balance failure.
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
sandbox/SWE_MOVING_TANK_P1_AUDIT.md. The optional refined startup uses
research-only SCRIMP DPHS scheduling hooks; no production defaults change.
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
    torque_amplitude: float = 0.0  # Historical periodic vertical torque [N m]
    # Research-only feedback spin-up experiment; None preserves every
    # historical physical forcing and its numerical trajectories.
    spinup_target_spin: float | None = None  # Asymptotic omega target [rad/s]
    spinup_relaxation_time: float = 1.0  # I_ref / feedback_gain [s]
    spinup_ramp_time: float = 0.5  # Smooth target command onset [s]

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
        if self.spinup_target_spin is not None:
            if (not np.isfinite(self.spinup_target_spin)
                    or self.spinup_target_spin <= 0):
                raise ValueError("Spin-up requires a finite POSITIVE target spin")
            if (not np.isfinite(self.spinup_relaxation_time)
                    or not np.isfinite(self.spinup_ramp_time)
                    or self.spinup_relaxation_time <= 0 or self.spinup_ramp_time <= 0):
                raise ValueError("Spin-up relaxation/ramp times must be finite and positive")
            if self.initial_spin != 0. or self.bump_height != 0.:
                raise ValueError("Spin-up requires initial_spin=0 and bump_height=0: start flat and at rest")
            if self.torque_amplitude != 0 or self.force_amplitude != 0:
                raise ValueError("Spin-up forbids additional periodic force/torque; use a separate experiment")


# ---------------------------------------------------------------
# 2. Independent NumPy version of the mechanical formulas
#    These functions work WITHOUT SCRIMP or PETSc, making reviews easy.
# ---------------------------------------------------------------
def integrate(x: np.ndarray, values: np.ndarray) -> float:
    """Integrate a genuine field on its stated spatial coordinate."""
    return float(np.trapezoid(values, x))


def centrifugal_parabola(xi: np.ndarray, cfg: Physics,
                         omega: float) -> np.ndarray:
    """Volume-preserving hydrostatic profile at constant omega.

    Reference only: never imposed as a state during physical spin-up.
    Assumes zero centre/relative velocity.
    """
    xi = np.asarray(xi, dtype=float)
    return cfg.mean_depth + omega**2/(2*cfg.gravity)*(
        xi**2 - cfg.length**2/12)


def spinup_inertia_reference(cfg: Physics) -> float:
    """Uniform-depth liquid plus empty-tank vertical inertia [kg m^2]."""
    return cfg.tank_inertia + (cfg.rho*cfg.width*cfg.mean_depth
                               *cfg.length**3/12)


def commanded_spin(t: float, cfg: Physics) -> float:
    """Time-dependent target, not the simulated angular speed."""
    if cfg.spinup_target_spin is None:
        return 0.
    return float(cfg.spinup_target_spin * (-np.expm1(
        -max(float(t),0.)/cfg.spinup_ramp_time)))


def applied_torque(t: float, omega: float, cfg: Physics) -> float:
    """Exact Python counterpart of the native GetFEM external torque."""
    periodic = cfg.torque_amplitude * np.sin(2*np.pi*float(t))
    if cfg.spinup_target_spin is None:
        return float(periodic)
    gain = spinup_inertia_reference(cfg)/cfg.spinup_relaxation_time
    return float(periodic+gain*(commanded_spin(t,cfg)-float(omega)))


def torque_macro_expression(cfg: Physics) -> str:
    """Use the REAL coupled algebraic angular speed om for feedback."""
    periodic = f"({cfg.torque_amplitude!r}*sin(2*pi*t))"
    if cfg.spinup_target_spin is None:
        # Preserve the exact historic macro string when spin-up is off.
        return f"{cfg.torque_amplitude}*sin(2*pi*t)"
    gain = spinup_inertia_reference(cfg)/cfg.spinup_relaxation_time
    return (f"({periodic}+({gain!r})*"
            f"(({cfg.spinup_target_spin!r})*"
            f"(1-exp(-t/({cfg.spinup_ramp_time!r})))-om))")


def physical_section(xi: np.ndarray, cfg: Physics, equilibrium: bool) -> np.ndarray:
    """Depth at t=0; either a wave or the exact centrifugal parabola.

    For a symmetric interval [-L/2,L/2], average(xi**2)=L**2/12.
    Thus adding (omega^2/(2g))*(xi**2-L**2/12) preserves mean depth.
    """
    if equilibrium:
        return centrifugal_parabola(xi,cfg,cfg.initial_spin)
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
                         algebraic_init: bool, integrator: dict,
                         bdf_startup_substeps: int = 1) -> None:
    """Apply original PETSc TS and DAE initialization settings verbatim.

    In particular, keep the direct/resistive-port numerical tolerances identical,
    the MPI direct solver choice and the pseudo-initializer time step.
    """
    # The algebraic initializer must not perturb the prescribed initial
    # *differential* states. SCRIMP v1.3.2 supports qualified nonlinear DAE
    # classes, but THIS new rotating model still needs native qualification.
    if type(bdf_startup_substeps) is not int or bdf_startup_substeps not in (1, 2, 4):
        raise ValueError('bdf_startup_substeps must be 1, 2 or 4')
    if bdf_startup_substeps > 1 and integrator.get('ts_type') != 'bdf':
        raise ValueError('Refined first interval is only available for BDF2')
    nmpi = MPI.COMM_WORLD.Get_size()
    scheme_opts = dict(
        ts_exact_final_time="matchstep",
        ts_adapt_type="none",
        # The accepted-state save interval may be smaller than the
        # physical dt during startup. The PETSc dt ceiling must still
        # permit the FULL target dt after the first interval.
        ts_adapt_dt_max=float(dt),
        ksp_type="gmres", pc_type="lu",
        pc_factor_mat_solver_type="mumps" if nmpi > 1 else "superlu",
        # Exactly the SAME nonlinear and linear tolerances for every
        # integrator; no reliance on run-specific PETSc default values.
        snes_atol=1e-11, snes_rtol=1e-12, snes_stol=1e-14,
        ksp_rtol=1e-12,
        t_0=0.0, t_f=float(final_time), dt=float(dt),
        # Save every accepted first-interval substep. Keep canonical
        # native_states.npz without interpolation or fabricated stages.
        dt_save=float(dt)/bdf_startup_substeps,
        init_step=True,
        init_step_ts_type="algebraic" if algebraic_init else "pseudo",
    )
    scheme_opts.update(integrator)
    # SCRIMP consumes this before constructing PETSc's options database.
    scheme_opts['bdf_startup_substeps'] = bdf_startup_substeps
    if not algebraic_init:
        scheme_opts["init_step_dt"] = dt * dt
    sys.set_time_scheme(**scheme_opts)

def set_tank_domain(sys, *, S, gf, cfg: Physics, mesh_size: float, quadrature_order: int) -> None:
    """Create the original SCRIMP 1-D domain and set Gauss quadrature before any bricks."""
    domain = S.Domain(
        "Interval", {"L": cfg.length, "h": mesh_size},
        # Interval meshes are built in memory; create no empty mesh/
        # directory in each MPI rank output. File-based geometries still
        # create their destination lazily via utils.mesh._mesh_file().
        mesh_output_dir=sys.get_output_path("mesh", create=False),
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
    """Register six pH states, native FEs, wall constraints and optional resistive port."""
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

    if viscosity_form == "resistive_port":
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
    sys.gf_model.add_macro("torque", torque_macro_expression(cfg))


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
    # Explicit resistive-port form: replace it with an algebraic port:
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
            S.Brick("R_resistive_momentum", "-e_r*Grad(Test_alpha_u)",
                    [1], position="effort"),
            S.Brick("R_resistive_flow", "f_r*Test_f_r", [1], position="flow"),
            S.Brick("R_resistive_gradient", "Grad(e_u)*Test_f_r",
                    [1], position="effort"),
            S.Brick("R_resistive_constitutive",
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


def canonical_viscosity_form(value: str) -> str:
    """Canonical representation of the viscous term, not the PFEM method.

    Historical `pfem` means an EXPLICIT (f_r, e_r) resistive port.
    Preserve it as an input alias for previously published commands.
    """
    if value == "pfem":
        return "resistive_port"
    if value not in ("direct", "resistive_port"):
        raise ValueError("viscosity_form must be direct or resistive_port")
    return value


# Old scientific archives called the resistive-port folder "pfem".
# New runs write only canonical names; readers accept BOTH spellings.
VISCOUS_PARITY_PASS = "PASS_VISCOUS_FORMULATION_PARITY_AND_WALL_DIAGNOSTICS"
LEGACY_VISCOUS_PARITY_PASS = "PASS_PFEM_DIRECT_PARITY_AND_WALL_DIAGNOSTICS"


def resistive_port_output_folder(parent: Path) -> Path:
    """Resolve canonical or historical viscosity *representation* archive."""
    canonical = Path(parent) / "resistive_port"
    legacy = Path(parent) / "pfem"
    if canonical.exists() and legacy.exists():
        raise ValueError(f"Ambiguous duplicate resistive-port directories: {parent}")
    return canonical if canonical.exists() else legacy


def create_scrimp_system(cfg: Physics, *, mesh_size: float, final_time: float,
                         dt: float, equilibrium: bool, output: Path,
                         scheme: str = "cn", algebraic_init: bool = True,
                         degree_h: int = 2, degree_u: int = 1,
                         quadrature_order: int = 5,
                         viscosity_form: str = "direct",
                         bdf_startup_substeps: int = 1):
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
    viscosity_form = canonical_viscosity_form(viscosity_form)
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
                         algebraic_init=algebraic_init, integrator=integrator,
                         bdf_startup_substeps=bdf_startup_substeps)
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
        # ONLY optional legacy dependency; the resistive-port, force/energy, media,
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
    if cfg.spinup_target_spin is not None:
        values.update({key: [] for key in (
            "spinup_command_omega", "spinup_torque_Nm",
            "spinup_profile_rms_current_parabola_m",
            "spinup_profile_rms_target_parabola_m",
            "spinup_max_abs_relative_speed_mps",
        )})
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
        T = applied_torque(float(t),omega,cfg)
        if cfg.spinup_target_spin is not None:
            current_profile=centrifugal_parabola(xi,cfg,omega)
            target_profile=centrifugal_parabola(
                xi,cfg,cfg.spinup_target_spin)
            values["spinup_command_omega"].append(commanded_spin(float(t),cfg))
            values["spinup_torque_Nm"].append(T)
            values["spinup_profile_rms_current_parabola_m"].append(
                float(np.sqrt(np.trapezoid((h-current_profile)**2,xi)/cfg.length)))
            values["spinup_profile_rms_target_parabola_m"].append(
                float(np.sqrt(np.trapezoid((h-target_profile)**2,xi)/cfg.length)))
            values["spinup_max_abs_relative_speed_mps"].append(
                float(np.max(np.abs(rel_u))))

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
    if "spinup_profile_rms_current_parabola_m" in data:
        diagnostics.update({
            "spinup_final_omega_radps":float(data["omega"][-1]),
            "spinup_final_command_omega_radps":float(data["spinup_command_omega"][-1]),
            "spinup_final_torque_Nm":float(data["spinup_torque_Nm"][-1]),
            "spinup_final_profile_rms_current_parabola_m":float(
                data["spinup_profile_rms_current_parabola_m"][-1]),
            "spinup_final_profile_rms_target_parabola_m":float(
                data["spinup_profile_rms_target_parabola_m"][-1]),
            "spinup_final_max_abs_relative_speed_mps":float(
                data["spinup_max_abs_relative_speed_mps"][-1]),
            "spinup_profile_norm_provenance":"sampled-xi trapezoidal RMS; not exact FE norm",
        })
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
        "  native_states.npz         Saved accepted PETSc state vectors (FE DOFs)",
        "  figures/GIF/HTML           Created later by swe_moving_tank_media.py",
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
    if "spinup_profile_rms_current_parabola_m" in data:
        report += [
            "",
            "SPIN-UP FROM FLAT REST (reference parabola NOT imposed):",
            f"  target omega       : {data['spinup_command_omega'][-1]:.6g} rad/s (ramped)",
            f"  actual omega       : {data['omega'][-1]:.6g} rad/s",
            f"  applied final torque: {data['spinup_torque_Nm'][-1]:.6g} N m",
            f"  profile RMS vs parabola at omega(t): {data['spinup_profile_rms_current_parabola_m'][-1]:.6g} m",
            f"  profile RMS vs target parabola: {data['spinup_profile_rms_target_parabola_m'][-1]:.6g} m",
            f"  max final relative speed: {data['spinup_max_abs_relative_speed_mps'][-1]:.6g} m/s",
            "  RMS is sampled-xi trapezoidal, NOT a FE-native L2 norm.",
            "  These are observations: reaching true equilibrium must be verified.",
        ]
    (folder / "summary.txt").write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report), flush=True)


def export_report(data: dict[str, np.ndarray], cfg: Physics,
                  folder: Path, *, equilibrium: bool,
                  numerical_config: dict[str, Any] | None = None) -> None:
    """Save numerical time series, native diagnostics and provenance only.

    Plotting/animation/HTML are delegated to swe_moving_tank_media.py.
    """
    budget = compute_report_budget(data)
    write_report_data(data, cfg, folder, numerical_config, budget)
    write_report_summary(data, folder, budget)




# ============================================================================
# 6. NATIVE GETFEM WALL & ENERGY DIAGNOSTICS (validated research v0.2)
# ============================================================================
# The following native diagnostics are part of saved solution evidence. They distinguish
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
    """Saved-state derivative, endpoint chord at n=1 and variable-step BDF2 later.

    PETSc TSBDF_Restart initializes with an INTERNAL BE half-stage then
    BDF2 to the first accepted endpoint. The n=1 backward chord is NOT
    that PETSc stage derivative. From n>=2, the BDF2 weights follow
    the actual two preceding ACCEPTED steps, including startup substeps.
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
    if dtprev<=0 or not np.isfinite(dtprev):
        raise ValueError("Non-positive previous BDF dt")
    older=np.asarray(coef[i-2])
    if older.shape!=q.shape:
        raise ValueError("BDF history coefficient shape changed")
    if np.isclose(dt,dtprev,rtol=1e-11,atol=1e-13):
        # Preserve qualified numerical results for uniform BDF2.
        return (3*q-4*qprev+older)/(2*dt)
    # Exact Lagrange derivative at t_i for arbitrary positive h_i,h_{i-1}.
    return (((2*dt+dtprev)/(dt*(dt+dtprev)))*q
            - ((dt+dtprev)/(dt*dtprev))*qprev
            + (dt/(dtprev*(dt+dtprev)))*older)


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


def append_native_wall_diagnostics(row, *, gf, im, model, mesh, afem, qfem, resistive_fem, acoef, qcoef, cfg, degree_h, degree_u, V, theta, is_port) -> None:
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
            erl,err,_,_=cell_traces(gf,resistive_fem,ecoef,x0,x1,degree_u-1)
            frl,frr,_,_=cell_traces(gf,resistive_fem,fcoef,x0,x1,degree_u-1)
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
    rows[index]['q_const_derivative_kind']=(
        'endpoint chord (NOT actual PETSc startup)' if index==1
        else 'variable-step BDF2 candidate')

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
        'q_weak_test_status':(
            'endpoint chord (NOT actual PETSc startup)' if index==1
            else 'variable-step BDF2 accepted-state candidate'),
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
    resistive_fem=system.ports['Viscous dissipation'].get_fem() if is_port else None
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
        mext=applied_torque(float(t),omega,cfg)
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
            afem=afem, qfem=qfem, resistive_fem=resistive_fem,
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
            # n=1 is only an endpoint chord (PETSc has an internal
            # half-step). n>=2 uses the actual variable-step BDF2
            # coefficients of the saved accepted states.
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
            'derivative_provenance':(
                'native accepted FE states, time-matched efforts; '
                'first interval ENDPOINT CHORD is not PETSc internal '
                'BDF2 startup half-stage; n>=2 variable-step BDF2'),
        })
    # Report start and post-startup separately. A very small BDF2
    # residual is evidence about the saved-node weak equation only;
    # PETSc startup/stage rates are NOT directly observed here.
    weak=[r for r in rows if 'q_linear_BDF_weak_residual_Nm' in r]
    if weak:
        last=weak[1:]
        result['weak_momentum_test_functions']=['phi=1','phi=xi']
        result['weak_momentum_derivative_provenance']=(
            'first saved endpoint chord (not PETSc startup); '
            'then variable-step BDF2 from native accepted state history')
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
def observables(mod, system, times, states, *, nu, is_port):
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
        if is_port:
            entry["diss_port"]=volume("e_r*f_r")
            entry["diss_constitutive"]=volume("4*rho*nu*alpha_h*f_r*f_r")
            entry["diss_gradient"]=volume("e_r*Grad(e_u)")
            entry["fr_norm2"]=volume("f_r*f_r")
            entry["er_norm2"]=volume("e_r*e_r")
        rows.append(entry)
    return rows


def compare_observables(base, resistive, *, atol=1e-8, rtol=2e-6):
    if len(base)!=len(resistive):
        raise ValueError("Different accepted state counts")
    fields=("P","D","Ptheta","theta","vt","om","mass","diss_direct")
    report={"max_differences":{},"max_rel_differences":{}}
    for key in fields:
        b=np.array([r[key] for r in base]);v=np.array([r[key] for r in resistive])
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
# Visualization now lives in swe_moving_tank_media.py. A failed GIF must
# not be confused with a failure of a numerical integrator or of the port laws.
# All physical values below come from (i) native GetFEM integrals collected by
# native_energy_and_walls, or (ii) an interpolation of accepted GetFEM states
# on the explicitly labeled plotting grid. The latter is for VISUALIZATION only.
#
# The time histories are accepted-state observations, *not* internal PETSc
# stage values. The wall-reaction figure deliberately leaves pressure,
# multiplier and viscous normal actions separate. There is NO claimed total
# physical tank load until its definition has been established independently.
# ============================================================================

















# ============================================================================
# 9. SAVED SOLUTIONS: single or paired native SCRIMP simulation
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
    base = asdict(Physics())
    if args.physics_preset == 'aircraft':
        base.update(AIRCRAFT_CANDIDATE)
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
            'format':'research SCRIMP time-stepping source plus tank simulation/tests/media'}



def save_native_states(path: Path, times, states) -> Path:
    """Save an accepted SCRIMP memory trajectory in the established NPZ format.

    This is the existing research driver's archive convention:
    `native_states.npz` contains `time` and full FE-coefficient `z`.
    The caller controls MPI ownership of the output: invoke on rank 0
    only for shared MPI destinations. This is NOT a PETSc checkpoint or
    the independent asynchronous trajectory writer.
    """
    t = np.asarray(times, dtype=np.float64)
    if isinstance(states, np.ndarray):
        z = np.asarray(states, dtype=np.float64)
    else:
        z = np.stack(
            [np.asarray(state, dtype=np.float64).reshape(-1)
             for state in states], axis=0)
    if (t.ndim != 1 or t.size < 2 or z.ndim != 2 or
            z.shape[0] != t.size or z.shape[1] < 1 or
            not np.isfinite(t).all() or not np.isfinite(z).all() or
            not np.all(np.diff(t) > 0.)):
        raise ValueError("Invalid accepted FE trajectory for native_states.npz")
    path = Path(path)
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite saved FE states: {path}")
    np.savez_compressed(path, time=t, z=z)
    return path



def mpi_root_action(mpi, label, action):
    """Only MPI rank zero may perform shared filesystem operations."""
    value = None
    failure = None
    if mpi.Get_rank() == 0:
        try:
            value = action()
        except BaseException as exc:
            failure = f"{type(exc).__name__}: {exc}"
    failure = mpi.bcast(failure, root=0)
    if failure is not None:
        raise RuntimeError(f"{label} failed on MPI rank 0: {failure}")
    return value


def mpi_collective_action(mpi, label, action):
    """Run on all ranks and surface local Python failures on every rank.

    This cannot recover from an error *inside* a hung PETSc collective.
    """
    value = None
    failure = None
    try:
        value = action()
    except BaseException as exc:
        failure = f"{type(exc).__name__}: {exc}"
    failures = mpi.allgather(failure)
    if any(item is not None for item in failures):
        details = "; ".join(f"rank {i}: {item}" for i, item in enumerate(failures)
                            if item is not None)
        raise RuntimeError(f"{label} failed: {details}")
    return value


def certify_mpi_native_states(mpi, times, states, global_dofs):
    """Check all ranks hold the same FULL saved FE trajectory.

    DPHS.monitor() uses PETSc Scatter.toAll to populate GlobalVec,
    whose entire coefficients are copied to solution['z'] on each rank.
    """
    def local_certificate():
        t = real_vec(times, 'accepted times')
        z = [real_vec(state, 'accepted global FE state') for state in states]
        ndof = int(global_dofs)
        if (ndof < 1 or len(t) != len(z) or len(t) < 2 or
                not np.all(np.diff(t) > 0) or
                any(state.size != ndof for state in z)):
            raise ValueError('Saved PETSc states are not full consistent global FE vectors')
        digest = hashlib.sha256()
        digest.update(np.asarray(t, dtype='<f8').tobytes())
        for state in z:
            digest.update(np.asarray(state, dtype='<f8').tobytes())
        return t, z, (len(t), ndof, digest.hexdigest())
    t, z, certificate = mpi_collective_action(
        mpi, 'native FE trajectory shape/finite validation', local_certificate)
    all_certificates = mpi.allgather(certificate)
    if any(item != certificate for item in all_certificates):
        raise RuntimeError('MPI ranks disagree on accepted times or full FE coefficients; '
                           'refusing to archive a partial/divergent trajectory')
    return t, z


def run_native_case(*, cfg, args, folder, viscosity_form, mpi):
    """PETSc/GetFEM on all ranks; rank zero only owns output files."""
    viscosity_form = canonical_viscosity_form(viscosity_form)
    mpi_root_action(mpi, f'create native output directory {folder}',
                    lambda: folder.mkdir(parents=True, exist_ok=False))

    def build():
        return create_scrimp_system(
            cfg, mesh_size=args.mesh_size, final_time=args.final_time,
            dt=args.dt, equilibrium=args.equilibrium, output=folder,
            scheme=args.scheme, algebraic_init=not args.pseudo_init,
            degree_h=args.degree_h, degree_u=args.degree_u,
            quadrature_order=args.quadrature_order,
            viscosity_form=viscosity_form,
            bdf_startup_substeps=args.bdf_startup_substeps)
    sys = mpi_collective_action(mpi, 'build SCRIMP GetFEM system', build)
    mpi_collective_action(mpi, 'PETSc/SLEPc native solve', sys.solve)

    def verify_solution():
        init = getattr(sys, 'initialization_report', None)
        if not args.pseudo_init and (
                not isinstance(init, dict) or init.get('status') != 'PASS'
                or not init.get('differential_initial_exact', False)):
            raise RuntimeError(f'Native algebraic initialization not qualified: {init}')
        if int(getattr(sys, 'last_ts_converged_reason', 1)) <= 0:
            raise RuntimeError('PETSc time solver did not converge')
        times = real_vec(sys.solution['t'], 'accepted times')
        states = [real_vec(z, 'accepted state') for z in sys.solution['z']]
        if (len(times) != len(states) or len(times) < 2 or
                np.any(np.diff(times) <= 0)):
            raise RuntimeError('Saved PETSc times/states are inconsistent')
        if not np.isclose(times[-1], args.final_time, rtol=0,
                          atol=max(1e-10, args.dt*1e-6)):
            raise RuntimeError(f'Final time does not match request: {times[-1]}')
        return init, times, states

    init, times, states = mpi_collective_action(
        mpi, 'verify native DAE initialization and accepted states', verify_solution)
    times, states = certify_mpi_native_states(
        mpi, times, states, sys.gf_model.nbdof())

    # Native GetFEM quadratures may be collective: NEVER run only on rank 0.
    data = mpi_collective_action(
        mpi, 'sample native GetFEM solution',
        lambda: sample_solution(sys, cfg, args.points,
                                weak_eh_audit=args.weak_eh_audit))
    rows = None
    if args.wall_audit or args.compare_viscosity_forms:
        rows = mpi_collective_action(
            mpi, 'assemble native GetFEM wall/energy diagnostics',
            lambda: native_energy_and_walls(
                sys, cfg, times, states, degree_h=args.degree_h,
                degree_u=args.degree_u,
                is_port=(viscosity_form == 'resistive_port'),
                scheme=args.scheme))

    def write_native_files():
        # Full certified states, NOT rank-local z.getArray() from PETSc TS.
        save_native_states(folder/'native_states.npz', times, states)
        export_report(data, cfg, folder, equilibrium=args.equilibrium,
                      numerical_config={
                          'scheme': args.scheme, 'viscosity_form': viscosity_form,
                          'mesh_size_m': args.mesh_size, 'dt_s': args.dt,
                          'bdf_startup_substeps': args.bdf_startup_substeps,
                          'final_time_s': args.final_time,
                          'degree_h': args.degree_h, 'degree_u': args.degree_u,
                          'quadrature_order_1d': args.quadrature_order,
                          'physics_preset': args.physics_preset,
                          'mpi_ranks': mpi.Get_size(),
                          'mpi_full_state_certified': True,
                          'diagnostics': {
                              'saved_node_energy': 'trapezoid, NOT native TS stages',
                              'hydrostatic_wall_load': 'not validated',
                              'beam_coupling': 'not implemented'},
                      })
        if rows is not None:
            write_csv(folder/'wall_energy_native.csv', rows)
            (folder/'wall_energy_summary.json').write_text(
                json.dumps(summarise_series(rows), indent=2)+'\n',
                encoding='utf-8')

    mpi_root_action(mpi, 'write certified native FE trajectory and diagnostics',
                    write_native_files)
    return {'system': sys, 'times': times, 'states': states,
            'data': data, 'rows': rows,
            'initializer': init or {'status': 'PSEUDO_UNQUALIFIED'},
            'viscosity_form': viscosity_form,
            'bdf_startup': sys.last_bdf_startup_report}



def scientific_limitations(args):
    limitations=[
        'This code implements only the coupled 1-D fluid + translating/yawing rigid tank; beam coupling is not implemented.',
        'The same mixed port-Hamiltonian PFEM discretization was tested with either direct weak viscosity or an explicit (f_r,e_r) resistive port; the qualified cases are documented separately.',
        'The accepted-node energy ledger uses time trapezoids, NOT actual PETSc TS internal-stage power.',
        'Hydrostatic wall pressure, normal viscous traction and weak multipliers are deliberately separated; no certified complete wall force/torque yet.',
        'The first accepted BDF endpoint chord is NOT the actual PETSc startup derivative: TSBDF_Restart has a hidden half-step; n>=2 uses variable-step BDF2 rates from saved FE states.',
        'Weak tests phi=1 and phi=xi sample two exactly representable CG functions; they do NOT reconstruct independent local wall tractions.',
        'The one-dimensional narrow-width fuel model is a research approximation, not physical aircraft/flight validation.',
    ]
    if args.physics_preset=='aircraft':
        limitations.append('Jet A-1/aircraft parameters are exploratory conference options and have NOT been qualified in this configuration.')
    if args.spinup_target_spin is not None:
        limitations.append(
            'Spin-up is an external proportional torque controller, not an imposed angular velocity. '
            'The centrifugal parabola is a theoretical constant-speed equilibrium reference; '
            'it is NOT injected as a numerical boundary or initial condition. '
            'The sampled-xi profile error does not prove convergence or FE-native accuracy.')
    if args.scheme=='theta_midpoint':
        limitations.append('Non-endpoint midpoint can leave saved DAE algebraic endpoints inconsistent; do not treat as qualified.')
    return limitations




def run_unified(args):
    """Collective native simulation, with rank-zero output ownership."""
    from mpi4py import MPI
    mpi = MPI.COMM_WORLD
    rank = mpi.Get_rank()
    output = args.output_dir.resolve()

    def prepare_output():
        if output.exists():
            if any(output.iterdir()) and not args.overwrite:
                raise ValueError(f'Nonempty output directory refused: {output}. Choose a NEW directory.')
            if args.overwrite:
                raise ValueError('--overwrite is disabled for this research campaign; '
                                 'choose a NEW --output-dir')
        output.mkdir(parents=True, exist_ok=True)

    mpi_root_action(mpi, 'prepare unique output root', prepare_output)
    cfg=physical_configuration(args)
    result={'status':'INCOMPLETE_OR_FAILED','parameters':asdict(cfg),
            'configuration':{k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
            'source':source_identity(), 'scientific_limitations':scientific_limitations(args),
            'figures':[],'gifs':[],'warnings':[]}
    try:
        if args.compare_viscosity_forms:
            if rank == 0: print('=== INDEPENDENT NATIVE VISCOSITY REPRESENTATIONS: DIRECT / RESISTIVE PORT ===',flush=True)
            if args.scheme=='theta_midpoint':
                raise ValueError('Nonendpoint midpoint disallowed for resistive-port comparison: saved DAE endpoints can be invalid')
            if rank == 0: print('[1/2] Native direct viscosity',flush=True)
            direct=run_native_case(cfg=cfg,args=args,mpi=mpi,folder=output/'direct',viscosity_form='direct')
            if rank == 0: print('[2/2] Native explicit resistive port f_r/e_r',flush=True)
            resistive=run_native_case(cfg=cfg,args=args,mpi=mpi,folder=output/'resistive_port',viscosity_form='resistive_port')
            if not np.allclose(direct['times'],resistive['times'],rtol=0,atol=1e-12):
                raise RuntimeError('Native accepted times differ')
            # Reuse v0.1 and v0.2 parity gates without the AST clone.
            fields=compare_native_fe_fields(direct['system'],direct['times'],direct['states'],
                                            resistive['system'],resistive['times'],resistive['states'],
                                            rtol=args.rtol)
            b=observables(None,direct['system'],direct['times'],direct['states'],nu=cfg.nu,is_port=False)
            v=observables(None,resistive['system'],resistive['times'],resistive['states'],nu=cfg.nu,is_port=True)
            scalar=compare_observables(b,v,rtol=args.rtol)
            dr=direct['rows']; pr=resistive['rows']
            fail=evaluate_gate(dr,pr,fields,scalar,rtol=args.rtol)
            result['direct']={'initializer':direct['initializer'],'wall_summary':summarise_series(dr),
                              'bdf_startup':direct['bdf_startup']}
            result['resistive_port']={'initializer':resistive['initializer'],'wall_summary':summarise_series(pr),
                            'bdf_startup':resistive['bdf_startup']}
            result['field_parity']=fields;result['scalar_parity']=scalar
            result['energy_max_abs_parity_J']=float(max(abs(a['H_native_J']-b['H_native_J']) for a,b in zip(dr,pr)))
            result['wall_sum_max_abs_parity_N']=float(max(abs(a['Y_weak_sum_N']-b['Y_weak_sum_N']) for a,b in zip(dr,pr)))
            # Report diagnostics independently of the PASS parity gate:
            # an unknown/nonzero candidate power residual is SCIENTIFIC
            # evidence, not an excuse to claim PETSc stage-power closure.
            for label,history_rows in (('direct',dr),('resistive_port',pr)):
                diagnostic=summarise_series(history_rows)
                if rank == 0 and 'max_abs_BDF_candidate_power_residual_W' in diagnostic:
                    print(f"BDF CANDIDATE POWER ({label}): "
                          f"max residual={diagnostic['max_abs_BDF_candidate_power_residual_W']:.6g} W; "
                          f"after startup={diagnostic['max_abs_BDF_candidate_power_residual_after_startup_W']}; "
                          "NOT actual PETSc TS stage data",flush=True)
                if rank == 0 and 'max_abs_linear_weak_residual_after_start_Nm' in diagnostic:
                    print(f"WEAK MOMENT TESTS ({label}): "
                          f"phi=1 after startup={diagnostic['max_abs_constant_weak_residual_after_start_N']:.6g} N; "
                          f"phi=xi after startup={diagnostic['max_abs_linear_weak_residual_after_start_Nm']:.6g} N m; "
                          "NOT internal PETSc TS rates; NOT local wall stresses",flush=True)
            if not all(x.get('status')=='PASS' for x in (direct['initializer'],resistive['initializer'])) and not args.pseudo_init:
                fail.append('Initialization did not pass')
            result['problems']=fail
            result['status']=VISCOUS_PARITY_PASS if not fail else 'FAIL_NUMERICAL_GATES'
        else:
            if rank == 0: print(f'=== SINGLE NATIVE {args.viscosity_form.upper()} RUN ===',flush=True)
            solo=run_native_case(cfg=cfg,args=args,mpi=mpi,folder=output/'native',viscosity_form=args.viscosity_form)
            result['native']={'initializer':solo['initializer'],
                              'states':len(solo['times']),
                              'bdf_startup':solo['bdf_startup'],
                              'wall_summary':summarise_series(solo['rows']) if solo['rows'] is not None else None}
            result['status']='PASS_NATIVE_SOLVE_WITH_DIAGNOSTICS'
    except BaseException as ex:
        result['failure']={'type':type(ex).__name__,'message':str(ex),
                           'traceback':traceback.format_exc()}
        if rank == 0: print('UNIFIED SCRIMP ERROR:',type(ex).__name__,str(ex),flush=True)
    # A PASS cannot be reported if a different rank failed.
    statuses = mpi.allgather(result['status'])
    if any(status != statuses[0] for status in statuses):
        result['status'] = 'INCOMPLETE_OR_FAILED'
        result['failure'] = {'type': 'MPIInconsistentStatus', 'ranks': statuses}

    def write_final_report():
        (output/'report.json').write_text(
            json.dumps(result, indent=2, default=str)+'\n', encoding='utf-8')
        print('UNIFIED STATUS:', result['status'], flush=True)
        print('Numerical report:', output/'report.json', flush=True)
        print('Render figures/GIFs separately: python sandbox/swe_moving_tank_media.py --output-dir',
              output, flush=True)
        if result['warnings']:
            print('Visualization warnings:', result['warnings'], flush=True)
        if result['status'].startswith('PASS_'):
            print('NOTE: complete wall force and PETSc TS-stage energy remain OPEN.',
                  flush=True)
        return 0 if result['status'].startswith('PASS_') else 2

    rc = mpi_root_action(mpi, 'write final native run report', write_final_report)
    return mpi.bcast(rc, root=0)

# ============================================================================
# 10. THREE-LEVEL TEMPORAL REFINEMENT (numerical evidence only)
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
# campaign folder, three self-contained solver reports, CSV and JSON.
# Figures and index.html are generated later with swe_moving_tank_media.py. It does NOT modify the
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
    --compare-viscosity-forms and --wall-audit qualified paths; skip optional GIFs:
    GIF generation would otherwise multiply time/refinement-study runtime.
    Every child still writes its original PNGs, CSVs, JSON and index.html.
    """
    import sys
    command=[sys.executable,str(Path(__file__).resolve()),
        '--compare-viscosity-forms','--wall-audit','--scheme','bdf',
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
    if args.bdf_startup_substeps > 1:
        command.extend(['--bdf-startup-substeps',
                        str(args.bdf_startup_substeps)])
    for key in ('length','width','rho','gravity','nu','tank_mass',
                'tank_inertia','mean_depth','bump_height','initial_spin',
                'force_amplitude','torque_amplitude','spinup_target_spin',
                'spinup_relaxation_time','spinup_ramp_time'):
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
    if report.get('status') not in (VISCOUS_PARITY_PASS, LEGACY_VISCOUS_PARITY_PASS):
        raise ValueError(f'Temporal level {level} is not qualified: {report.get("status")}')
    if report.get('problems'):
        raise ValueError(f'Temporal level {level} reports problems: {report["problems"]}')
    rows=[]
    for kind in ('direct','resistive_port'):
        info=(report.get(kind) if kind != 'resistive_port'
              else report.get('resistive_port',report.get('pfem')))
        if info['initializer'].get('status')!='PASS':
            raise ValueError(f'No algebraic initializer PASS in {kind} {level}')
        values=info['wall_summary']
        # Count genuinely accepted endpoint states. With 4 first-interval
        # quarter-steps the intermediate second interval uses 2 half-steps
        # to keep consecutive BDF2 step ratios <=2, instead of a 4x jump.
        startup_count=int(report.get('configuration',{}).get('bdf_startup_substeps',1))
        if startup_count not in (1,2,4):
            raise ValueError('Unrecognized BDF startup configuration in native report')
        extra_states={1:1,2:2,4:5}[startup_count]
        if values.get('states')!=number_of_steps+extra_states:
            raise ValueError(f'Saved-state count inconsistent with dt/startup in {kind} {level}')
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
    for form in ('direct','resistive_port'):
        r=sorted([row for row in rows if canonical_viscosity_form(row['formulation'])==form],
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




def save_time_study_data(directory:Path, rows:list[dict],
                         orders:list[dict], details:list[dict]) -> None:
    """Save the three-level native statistics (no media-generation dependency)."""
    keys=list(rows[0].keys())
    with (directory/'time_study.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(rows)
    content={'status':'PASS_THREE_LEVEL_NATIVE_TIME_STUDY',
        'derivative_caveat':'Saved-state BE/BDF2 candidates, NOT internal PETSc TS stage derivatives',
        'convergence_caveat':'Fixed FE mesh; observed halving slopes only, not a proven temporal order',
        'wall_caveat':'Hydrostatic/viscous/multiplier terms not yet a certified physical total force',
        'results':rows,'observed_ledger_halving_slopes':orders,'cases':details}
    (directory/'time_study.json').write_text(json.dumps(content,indent=2)+'\n',encoding='utf-8')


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
            print(f'  Native level PASS: direct/resistive_port, {nsteps} BDF steps',flush=True)
        orders=temporal_study_orders(all_rows)
        save_time_study_data(base,all_rows,orders,details)
        for row in all_rows:
            print('TEMPORAL ROW:',row['formulation'],
                  f'dt={row["dt_s"]:g}',
                  f'R_H={row["final_energy_accepted_trap_defect_J"]:.8g} J',
                  f'post-start residual={row["max_abs_BDF_candidate_power_residual_after_startup_W"]:.4g} W',flush=True)
        for entry in orders:
            print('OBSERVED HALVING SLOPE (not a proven order):',entry,flush=True)
        print('TIME STUDY STATUS: PASS_THREE_LEVEL_NATIVE_TIME_STUDY',flush=True)
        print('Generate study figures: python sandbox/swe_moving_tank_media.py --output-dir',base,flush=True)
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






def main(argv: list[str]|None=None) -> int:
    """Solve/save coupled fluid and tank; tests and media are separate files."""
    ap=argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('--self-test',action='store_true',help='Compatibility alias for separate swe_moving_tank_tests.py')
    ap.add_argument('--output-dir',type=Path,
                    default=Path('sandbox/outputs/swe_moving_tank/viscous_forms_pilot'))
    ap.add_argument('--physics-preset',choices=('research','aircraft'),default='research',
                    help='Aircraft preset is a CONFERENCE PROPOSAL, not validated physical aircraft')
    ap.add_argument('--viscosity-form',choices=('direct','resistive_port','pfem'),
                    default='direct',
                    help='Representation inside mixed PFEM: direct weak viscosity or explicit resistive port. The old value pfem is a deprecated input alias.')
    ap.add_argument('--compare-viscosity-forms','--compare-pfem',
                    dest='compare_viscosity_forms',action='store_true',
                    help='Compare direct weak viscosity and explicit resistive port; --compare-pfem is deprecated')
    ap.add_argument('--time-study',action='store_true',
                    help='Run 3 native BDF comparisons (dt, dt/2, dt/4), save numerical data only')
    ap.add_argument('--analyze-time-study',action='store_true',
                    help='Analyze 3 existing native time-study subdirectories, NO new GetFEM/PETSc solves')
    ap.add_argument('--analyze-mechanical-exchange',action='store_true',
                    help='Audit EXISTING native 3-level time-study wall/momentum data; no new solver runs')
    ap.add_argument('--wall-audit',action='store_true',help='Use GetFEM FE traces and reconstruct independent force/energy diagnostics')
    ap.add_argument('--no-gifs',action='store_true',help='Legacy no-op: media are generated separately')
    ap.add_argument('--gif-frames',type=int,default=48,help='Legacy no-op: pass this to swe_moving_tank_media.py')
    ap.add_argument('--gif-fps',type=int,default=8,help='Legacy no-op: pass this to swe_moving_tank_media.py')
    ap.add_argument('--mesh-size',type=float,default=.1)
    ap.add_argument('--degree-h',type=int,default=2)
    ap.add_argument('--degree-u',type=int,default=2)
    ap.add_argument('--quadrature-order',type=int,default=9)
    ap.add_argument('--dt',type=float,default=.002)
    ap.add_argument('--bdf-startup-substeps',type=int,choices=(1,2,4),default=1,
                    help='Research opt-in: refine ONLY the first physical BDF dt interval using native PETSc accepted steps; 1 preserves baseline')
    ap.add_argument('--final-time',type=float,default=.04)
    ap.add_argument('--spinup-target-spin',type=float,default=None,
                    help='Research spin-up: target omega [rad/s], requiring --initial-spin 0 --bump-height 0')
    ap.add_argument('--spinup-relaxation-time',type=float,default=None,
                    help='Spin feedback time constant I_ref/K [s]; default 1 s')
    ap.add_argument('--spinup-ramp-time',type=float,default=None,
                    help='Time constant for smooth target 1-exp(-t/ramp) [s]; default .5 s')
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
    # Backward-compatibility warning is research-only; argparse still
    # accepts the old flag so all previously documented runs replay.
    import sys
    passed_args=list(argv) if argv is not None else sys.argv[1:]
    if '--compare-pfem' in passed_args:
        print('DEPRECATED: --compare-pfem compares TWO viscous realizations '
              'inside PFEM; use --compare-viscosity-forms.',flush=True)
    if args.viscosity_form == 'pfem':
        print('DEPRECATED: --viscosity-form pfem means resistive_port; '
              'PFEM denotes the mixed pH discretization used by BOTH forms.',
              flush=True)
    args.viscosity_form=canonical_viscosity_form(args.viscosity_form)
    if args.self_test:
        from swe_moving_tank_tests import unified_self_test
        unified_self_test();return 0
    if args.analyze_mechanical_exchange:
        if args.analyze_time_study or args.time_study or args.compare_viscosity_forms:
            ap.error('--analyze-mechanical-exchange only reads existing native study data')
        from swe_moving_tank_media import analyze_existing_mechanical_exchange
        return analyze_existing_mechanical_exchange(args.output_dir)
    if args.analyze_time_study:
        if args.time_study or args.compare_viscosity_forms:
            ap.error('--analyze-time-study only post-processes existing output; do not combine with solver flags')
        from swe_moving_tank_media import analyze_existing_time_study
        return analyze_existing_time_study(args.output_dir)
    try:
        validate_fe_degrees(args.degree_h,args.degree_u)
        validate_quadrature_order(args.quadrature_order)
        if (args.dt<=0 or args.final_time<=0 or args.mesh_size<=0
                or args.points<7):
            raise ValueError('Require mesh_size, dt and final_time positive, points>=7')
        if args.gif_frames<2 or args.gif_fps<1:
            raise ValueError('GIF frames and fps must be positive')
        if args.compare_viscosity_forms and args.pseudo_init:
            raise ValueError('Viscosity-form parity requires native algebraic DAE initialization, not --pseudo-init')
        if args.spinup_target_spin is not None and args.equilibrium:
            raise ValueError("Spin-up must start from a flat free surface, not --equilibrium")
        if args.bdf_startup_substeps>1 and args.scheme!='bdf':
            raise ValueError('--bdf-startup-substeps>1 requires --scheme bdf')
        if args.time_study:
            from mpi4py import MPI
            if MPI.COMM_WORLD.Get_size() != 1:
                raise ValueError('--time-study launches serial child processes; '
                                 'do not run it under mpiexec -n 2/4')
            if args.scheme!='bdf' or args.pseudo_init:
                raise ValueError('--time-study requires native BDF and algebraic initialization')
            temporal_study_steps(args.final_time,args.dt)
            return run_temporal_study(args)
        if args.compare_viscosity_forms and (args.degree_h!=2 or args.degree_u!=2 or args.quadrature_order!=9):
            print('WARNING: only CG2/CG2--DG1 Q9 was physically qualified previously.',flush=True)
        if args.scheme!='bdf' and (args.wall_audit or args.compare_viscosity_forms):
            print('WARNING: saved-state BDF derivative reconstruction disabled outside BDF.',flush=True)
        return run_unified(args)
    except (ValueError,RuntimeError) as exc:
        ap.error(str(exc))



if __name__ == '__main__':
    raise SystemExit(main())
