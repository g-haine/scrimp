# Issue #43 — rank-reduced DAE initial KKT: serial reference gate

This **research-only, opt-in** implementation is the native PETSc/MUMPS
**serial oracle** against which the later distributed PETSc/SLEPc rank
reduction must be qualified. This is **not** #43 completion, and neither
MPI>1 nor an arbitrary-index DAE is supported by this first gate.

## What was already known

For the unmodified fluid/tank diagnostic with 658 DOFs (326 differential,
332 algebraic), the original algebraic Jacobian Jaa has rank 330 and
nullity 2. A full [M,J[:,a];J[a,:],0] 990x990 KKT is **structurally
singular**. The previously tested *in-memory* prototype v0.6.1 built
a reduced 328x328 KKT, whose serial MUMPS physical residuals were small,
and completed four BDF steps (five states) for nu=0. The v0.6.1
monkey-patch is **NOT** the new implementation.

## New production-tree components (never imported by default)

- `scrimp/utils/rank_reduced_reference.py`: generic, geometry-agnostic,
  bounded real serial reference (maximum 2048 total DOFs and 512
  algebraic DOFs), with a dense NumPy SVD for independent **left and
  right** algebraic nullspaces, explicit rank ambiguity rejection,
  sparse reduced KKT assembly, independent SciPy and PETSc/MUMPS solves,
  recovery of the original-order [zdot, reaction] vector, and full
  unreduced KKT residual certificates.
- `scrimp/utils/sparse_index_reduced_dae.py`: only the already-existing
  final KKT solve is conditionally redirected by the **opt-in**
  `SCRIMP_DAE_RANK_REDUCED_REFERENCE=1`. The current algebraic
  projection, original DAE IFunction, differentiated-constraint checks,
  exact differential initial state, and final acceptance/rollback
  paths remain in force. The structurally singular full KKT is assembled
  for verification, **not factorized** in this mode.
- `tests/test_rank_reduced_reference.py`: 10 solver-free regressions.

Without the environment variable, `SCRIMP_DAE_RANK_REDUCED_REFERENCE=0`
(default) uses the **unmodified** original sparse KSP pathway.

This is purposely a serial reference: an attempt to use this opt-in
backend on MPI>1 raises an explicit unsupported error; **it never
gathers** a distributed PETSc matrix into NumPy.

## Local checks and native qualification gate

Solver-free validation (outside GetFEM/PETSc): 10 tests PASS for two
independent hidden constraints, non-normal Jaa with distinct left/right
nullspaces, regular rank, incorrect RHS, non-semi-explicit mass,
singular reduced KKT, near-cutoff rank, wrong reconstructed solution,
MPI refusal, and bounded serial memory.

The full modified `sparse_index_reduced_dae.py` and PETSc/MUMPS call
**have not yet been executed natively in the target Docker**. Before
claiming #43 serial support:

```bash
cd /work
python -m py_compile \
  scrimp/utils/rank_reduced_reference.py \
  scrimp/utils/sparse_index_reduced_dae.py \
  tests/test_rank_reduced_reference.py
python tests/test_rank_reduced_reference.py

SCRIMP_DAE_ALGEBRAIC_BACKEND=sparse \
SCRIMP_DAE_RANK_REDUCED_REFERENCE=1 \
python sandbox/swe_moving_tank_scrimp.py \
    --viscosity-form direct --scheme bdf \
    --mesh-size 0.025 --degree-h 2 --degree-u 2 \
    --quadrature-order 9 --nu 0 \
    --dt 0.0005 --final-time 0.002 \
    --output-dir sandbox/outputs/swe_moving_tank/issue43_serial_reference
```

This one native case must check rank(Jaa)=330, nullity 2,
reduced size 328; a positive PETSc/MUMPS reason, verified SciPy
comparison, original full KKT and differentiated DAE residuals,
bitwise-preserved differential initial coefficients, finite fields,
4 accepted BDF steps and no solver failure. A failed gate does not
license relaxing tolerances or changing prescribed physical data.

## Next stages (not implemented here)

1. Native serial reference qualification on 658 DOFs and a no-regression
   smaller regular DAE (rank 0), with full archived reports and comparison
   to the successful *historical* v0.6.1 native reference.
2. Replace bounded dense nullspace computation by **distributed
   PETSc/SLEPc**, certify *both* left/right nullspaces and their dimension
   with a scale-aware, rank-gap-aware policy; reject ambiguous spectra.
3. Assemble and solve the **reduced** distributed KKT from the
   certified subspaces. Reconstruct physical rates/reactions with
   correct PETSc MPI ownership and gauge policy, and accept only after
   checking the original IFunction and differentiated constraints.
4. Qualify MPI 1/2/4, increasing mesh sizes, consistent/inconsistent
   cases, and linear/nonlinear time-dependent controls. Measure
   performance before proposing a default.
5. Update #43 with native evidence. **Master integration follows later,
   separately.** First-step BDF accuracy and the spin-up/hold/relax
   physical study are distinct subsequent tasks.

No beam, no SCRIMP release/version commitment, no automatic GitHub CI.

## Experimental distributed backend (source staged; native MPI pending)

See [`ISSUE43_DISTRIBUTED_SLEPC_EXPERIMENT.md`](ISSUE43_DISTRIBUTED_SLEPC_EXPERIMENT.md) for the opt-in PETSc/SLEPc solver, its limitations and MPI gate. The qualified `rank_reduced_reference.py` reference and the default sparse path remain intact. **No native qualification claimed yet.**
