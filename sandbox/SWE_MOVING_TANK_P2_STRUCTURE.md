# P2 — Fluid + translating/yawing rigid tank: port-Hamiltonian structure audit

**Date:** 2026-12-09  
**Research branch:** `research/sloshing-tank`  
**Exact source:** `sandbox/swe_moving_tank_scrimp.py`, SHA-256
`d51ca9a09e4abe9196e9169b0c471a923d87afebe5232031cb5f2659520cd041`
(P1-D3, Git blob `3906f4de8213f6cb07e5f5d5a70e2301f679778b`).  
**Native evidence:** user-supplied `p1d3_qualification.zip` compared with
`p1d2_qualification.zip` (data archives are retained locally and **not committed**).  
**Scope:** the existing one-dimensional hydrostatic fluid coupled to one
horizontal translating and yawing rigid tank. **No beam or beam coupling**.

This note distinguishes (i) exact algebraic/formal implications of the source,
(ii) observed results from ONE native reference case, and (iii) properties
that still require dedicated assembled-operator or PETSc-stage tests. It
does **not** claim a structure-preserving BDF integrator or a complete wet
tank-shell traction reconstruction.

## 1. Physical state and reduced Hamiltonian

Set `I=[-ell/2,ell/2]`, with the GetFEM mesh coordinate `X in [0,ell]`
and macro `xi=X-ell/2`. The fluid variables are `a=alpha_h=b*h>0`
and `q=alpha_u=rho*(u+V*cos(theta))`; hence the *relative* speed is
`u=q/rho-V*cos(theta)`, and the transverse absolute speed used in the
reduced kinetic energy is `w=-V*sin(theta)+xi*omega`.

The four lumped canonical variables are `(P,D,Ptheta,theta)`. `V=vt`
and `omega=om` are algebraic unknowns, **not extra ODE states**.
Write `a_k = integral_I xi^k a dxi` (`k=0,1,2`), and

```text
A = cos(theta) * integral_I(a*q)
B = Mt + rho*sin(theta)^2*a0
C = -rho*sin(theta)*a1
J = Jt + rho*a2

 [B  C] [V    ]   [P-A   ]
 [C  J] [omega] = [Ptheta]
```

With positive tank mass/inertia, density and positive section, this 2x2
matrix is positive definite: `B>0`, and

```text
det = Mt*Jt + Mt*rho*a2 + Jt*rho*sin(theta)^2*a0
      + rho^2*sin(theta)^2*(a0*a2-a1^2) > 0,
```

because `a0*a2-a1^2 >= 0` by weighted Cauchy–Schwarz. This is a
**formal physical-domain property**, not a numerical guarantee if a FE
representation becomes nonpositive between sampling nodes.

The reduced Hamiltonian, with `V` and `omega` solved from the
inertia constraint for fixed `a,q,P,Ptheta,theta`, is

```text
H = integral_I [ a*q^2/(2*rho) + rho*a*w^2/2
                + rho*g*a^2/(2*b) ] dxi
    + Mt*V^2/2 + Jt*omega^2/2.
```

The source implements the following *reduced* efforts:

```text
e_h      = q^2/(2*rho) + rho*g*a/b - V*cos(theta)*q - rho*w^2/2
e_u      = u = q/rho - V*cos(theta)
e_P      = V                 e_D = 0
e_Ptheta = omega
e_theta  = rho*V * integral_I a*(u*sin(theta)+xi*omega*cos(theta)) dxi.
```

**Essential weighted duality:** `delta H/delta q = a*e_u`, NOT `e_u`.
This explains the selective native mass brick
`M_longitudinal: a*q*Test_q, dt_variables=('alpha_u',)`, which
represents `a*partial_t(q)` and **not** `partial_t(a*q)`.
Replacing it would change the PDE and invalidate the cancellation below.

## 2. Formal weak skew interconnection (not a BDF identity)

Let `(f,g) = integral_I f*g dxi`. Testing the two existing fluid
flow equations with their effort fields yields, in source notation,

```text
(a_t,e_h)       = +(a*e_u, partial_x e_h)                         [J_area]
(a*q_t,e_u)     = -(a*partial_x e_h,e_u) - (e_r,partial_x e_u)
                   + sum_side Y_side * trace_side(e_u)             [J_longitudinal + R + wall]
```

For direct viscosity, `e_r` in the second line is *notation only*
for the eliminated `4*rho*nu*a*partial_x e_u`. The two inviscid
bulk terms cancel **without integrating by parts**: they are the
weighted finite-element skew pairing built into the two SCRIMP bricks.

The canonical lumped equations pair `(P,D)` and
`(Ptheta,theta)`. Contracting with `(e_P,e_D,e_Ptheta,e_theta)`
cancels the two internal mechanical exchanges, leaving
`F(t)*V + M(t)*omega`.

The wall multiplier `Y_side` occurs in the `q` equation;
the wall `U_side=0` imposes zero *relative* `e_u` trace.
Consequently the **closed-wall** power contribution
`sum Y_side*trace_side(e_u)` vanishes. No signed open-wall power
law is asserted here: this code is not an open-fluid-port model.

**Conditional formal balance:**

```text
dH_h/dt = F(t)*V + M(t)*omega - D_h,
D_h = integral_I 4*rho*nu*a*(partial_x e_u)^2 dxi >= 0
```

provided `a>0`, `nu>=0`, the reduced discrete efforts are
paired consistently with the *same* quadrature as the dynamic mass
bricks, all Galerkin and algebraic equations are satisfied, and
`e_u=0` on both walls. The representation of `e_h` is a
**weak FE projection**: the exact discrete chain rule must still
be tested against the *actual* assembled and quadrature-evaluated
finite-dimensional Hamiltonian, not inferred from a sampled plot.

## 3. Explicit PFEM resistance: why elimination recovers direct viscosity

The native driver uses `e_u in CG(p_u)` and the resistive effort/flow
`(f_r,e_r)` in `R_h=DG(p_u-1)`. The constitutive/interconnection
bricks express, weakly for every `z,eta in R_h`,

```text
(f_r,z) = (partial_x e_u,z)
(e_r,eta) = (4*rho*nu*a*f_r,eta).
```

Because the elementwise derivative of a CG(`p_u`) function lies in
DG(`p_u-1`), the first equality gives
`f_r=partial_x e_u` as a member of `R_h` (assuming a nonsingular
mass matrix and consistent quadrature). The second says **`e_r`
is the L2 projection** of the generally higher-degree product
`4*rho*nu*a*f_r` into `R_h`.

For **any** momentum test `psi in CG(p_u)`,
`partial_x psi in R_h`; choosing `eta=partial_x psi`
therefore gives

```text
(e_r,partial_x psi)
  = (4*rho*nu*a*partial_x e_u,partial_x psi).
```

Hence eliminating the two algebraic port variables gives precisely
the *tested* direct viscous GetFEM brick at the Galerkin/quadrature
level. This is a specific **weak equivalence**, not pointwise
`e_r=4*rho*nu*a*partial_x e_u` and not equality of independent
physical boundary tractions.

The resistive power follows by testing the constitutive law with
`eta=f_r`:

```text
(e_r,f_r) = (4*rho*nu*a*f_r,f_r) >= 0,
```

again subject to positive section, positive integration weights and
converged algebraic equations. The contribution to `dH_h/dt` is
`-(e_r,f_r)`. For the qualified CG2/CG2/DG1, Gauss-9 case,
the numerical maximum `|(e_r,f_r)-(4*rho*nu*a*f_r,f_r)|` was
`1.3877787807814457e-16 W`.

**Important:** the native wall-gradient proxy does not generally
coincide pointwise with the DG-projected trace of `e_r`:
`max_abs_er_trace_vs_gradient_N=1.133940431209679e-05 N`
in the qualified run. This is compatible with L2 projection; it is
not proof of a complete physical end-wall load.

## 4. What the P1-D3 native archive actually establishes

The supplied P1-D3 and P1-D2 ZIPs contain 34 matching relative file
paths. **31/34 files are byte-identical** (including direct/PFEM
`fields.npz`, FE weak and power diagnostics, numerical CSV/JSON,
14 PNGs and HTML); the other three are two SCRIMP runtime logs
and `report.json`. In `report.json` exactly two fields differ:
`source.sha256` and `configuration.output_dir`.

Case: `ell=2 m`, `b=1 m`, `rho=1000 kg/m^3`,
`nu=0.001 m^2/s`, h-mesh=0.1 m, CG2/CG2, PFEM DG1,
Gauss order 9, `dt=0.002 s`, `T=0.04 s`, **20 accepted BDF
steps for each independent solve**, 21 saved states, no rejected
steps and no nonlinear solver failure; DAE initialization passed.

| Quantity | Direct | Explicit PFEM |
|---|---:|---:|
| max post-startup constant weak momentum defect | 2.7112029288e-10 N | 2.9297864135e-10 N |
| max post-startup linear weak moment defect | 1.0512923865e-11 N m | 1.1441292358e-11 N m |
| max post-startup reconstructed BDF power defect | 3.4916770308e-9 W | 4.7231764888e-9 W |
| max relative mass drift, native FE volume | 9.0333289348e-16 | 9.0333289348e-16 |
| max relative wall speed | 7.7337471279e-17 m/s | 2.5363705273e-17 m/s |
| accepted-state final trapezoidal energy defect | -1.0688466554e-3 J | -1.0688466518e-3 J |

The source's `evaluate_gate()` certifies field/scalar parity,
mass, closed-wall kinematics/power, nonnegative dissipation, and
the PFEM resistive port identity. The two weak residuals and the
BDF candidate power **are additional inspected diagnostics, NOT
currently explicit gate thresholds**; do not infer a full Galerkin
residual bound from two test functions.

### Energy-ledger normalization matters

For direct viscosity on this archived trajectory:
`H(0)=22396.521650846265 J`;
`H(T)=22396.518208576785 J`;
`W_ext=0`;
`L_trap=0.0023734228253292954 J` and

```text
R_trap = H(T)-H(0)-W_ext+L_trap
       = -0.0010688466553997146 J.
```

Its absolute size is `4.7724e-8` relative to the **large total
Hamiltonian**, but `|R_trap|/L_trap=0.45034` (about **45%**
of the accumulated dissipation). This is **not** a near-exact
time-discrete energy law. The first accepted-step reconstructed
BE rate is *not* the actual PETSc TS startup rate: including that
step, weak moment and power candidates have much larger residuals.
The previous three-level time study showed approximately quadratic
decay of this **postprocessed trapezoidal ledger defect**, not
proof that BDF is energy conserving or that all FE fields converge
at order two.

The value `min_water_depth` in `metrics.json` is obtained from
sampled visual fields. It is not a positivity certificate on all
element quadrature points or at every solver stage.

## 5. P2 verification plan and acceptance rules

1. **P2-A — this structure audit (documentation only):** record the
   reduced Hamiltonian, positive global inertia, weighted mass,
   formal skew cancellation, PFEM weak elimination and the archive
   evidence/limitations. **Done; no Python or SCRIMP code changed.**
2. **P2-B — all-DOF native weak check:** assemble independent residual
   pairings for *every* CG test basis function (mass, weighted momentum,
   lumped mechanics, wall constraints) on multiple accepted states.
   Test the complete algebraic state, not just `phi=1,xi`. Record
   absolute and suitably scaled residuals and distinguish the
   **actual PETSc TS derivative** from a saved-node candidate.
   A first accepted-state derivative should not be mislabeled BE.
3. **P2-C — discrete power/gradient audit:** compare directional
   differences of the **native quadrature-discrete reduced H** with
   GetFEM co-state/mass pairings at fixed `P,Ptheta`; verify
   assembled weighted skew contraction, mechanical coupling,
   sign of `(e_r,f_r)`, and closed-wall port power for random
   physically admissible states. Use exact native degrees, quadrature
   and actual FE coefficients; test `nu=0` as a dissipation control.
   Where feasible, inspect PETSc TS stage residual/power separately
   from accepted-node trapezoidal diagnostics.
4. **P2-D — qualification of both discretizations:** repeat native
   direct/PFEM parity beyond one mesh and at different `p_u` when
   supported by SCRIMP/FE descriptors. Check positivity at native
   quadrature points; separately assess the DG projection residual
   and any asserted wall-load reconstruction. Define scaled
   tolerances **before** checking cases.
5. **P3 — only after P2 gates:** construct a longer, physically
   interpretable fluid+tank demonstration, with mesh/time refinements,
   stability/positivity monitoring and reproducible plots from this
   same Python driver. Do not equate time-step ledger convergence with
   spatial convergence or prove shell stresses that the 1-D model
   does not resolve.

No beam tasks are authorized. Do not modify SCRIMP production sources,
start GitHub Actions for routine checks, or create a separate simulation
project merely to perform this research.

**Current status:** P1 native refactoring is closed for the 20-step
reference. P2-A formal assessment is recorded; P2-B/C/D tests remain to
be implemented and qualified. This note is a mathematical/numerical
audit, **not** a claim of a full structure-preserving discretization.
