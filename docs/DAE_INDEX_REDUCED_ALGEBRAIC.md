# SCRIMP — automatic index reduction for algebraic DAE initialization

## Scope and compatibility

`init_step_ts_type="algebraic"` remains the single user-facing strategy.
The qualified distributed **linear** projection is unchanged. When the
system has nonlinear mass/stiffness or global lumped variables, SCRIMP
uses the guarded rank-revealing backend in
`scrimp/utils/index_reduced_dae.py`.

The extension is model independent and **not** a generic high-index
DAE solver. This first backend handles real semi-explicit systems
of manageable size, serial MPI=1, with regular index-one or
one-step index-two reductions.

## Derivation

Write the assembled residual as
[
F(t,z,dot z)=M(z)dot z+R(t,z)=0,quad
z=(x,a),quad M_{a,:}=M_{:,a}=0.
]
Preserve the user-provided differential coefficients `x0`, and find
`a0` satisfying `R_a(t0,x0,a0)=0` by rank-revealing projection.

Define `J_aa = ∂R_a/∂a`. In a rank-deficient case, write
`J_aa V=0` and `Wᵀ J_aa=0`. The unobservable algebraic directions
`V η` influence the differential dynamics through `J_da`.
The differentiated hidden constraints, after eliminating the unknown
algebraic time derivatives, are `Wᵀ J_ad xdot=-Wᵀ ∂_t R_a`.

Then solve
[
egin{bmatrix}
 M_{dd}&J_{da}V\
 W^	op J_{ad}&0
end{bmatrix}
egin{bmatrix}dot x\etaend{bmatrix}
=
-egin{bmatrix}R_d\W^	op partial_t R_aend{bmatrix}.
]
Accept only when the production PETSc `IFunction`, all original
algebraic constraints, and differentiated constraints meet independent
numerical tolerances. Never alter original differential coefficients.
Never invoke a hidden pseudo-TS.

## Guardrails and future work

- The rank-revealing nonlinear backend is **serial dense**, maximum
  512 total DOFs by default, configurable via
  `init_algebraic_dense_max_dofs` (hard cap 4096).
- Singular/ill-conditioned index-reduced KKT, nonzero algebraic mass
  rows or columns, incompatible initial data, complex values,
  unsupported MPI and excessive size all raise explicit errors.
- Nonlinear algebraic constraints are projected by Newton with SVD;
  the terminal full native IFunction is always checked. General
  nonlinear non-affine reaction branches requiring higher-order
  manifold derivatives remain unsupported.
- The existing PETSc-distributed *linear* `algebraic` path and
  explicit `pseudo`, `bdf`, `nonlinear_affine` remain unchanged.
- Scaling the rank detection/Schur blocks to sparse MPI is subsequent
  qualification work; do not claim a generic MPI higher-index solver.

Tests:
`tests/test_dae_index_reduced_core.py` (synthetic matrices) and
`tests/test_sloshing_generic_algebraic_init.py` (native GetFEM/PETSc,
constrained PDE+ODE, nonlinear mass and global scalar).
