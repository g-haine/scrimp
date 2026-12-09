# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Native sparse bordered algebraic rate reconstruction for issue #43.

Given A=Jaa, certified orthonormal W=ker(A.T), V=ker(A),
reconstruct the algebraic rate and its right-nullspace gauge using

    [ A    W ] [ adot ] = [ rhs ]
    [ V.T  0 ] [  mu  ]   [  0  ].

For consistent rhs, mu~=0 and V.T*adot=0. A dense pseudo-inverse
or normal-equations LSQR is neither formed nor used. PETSc/MUMPS
operates on sparse distributed AIJ and the original A*adot=rhs
and gauge defects are certified independently of the bordered solve.
"""
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc

from scrimp.utils.rank_reduced_distributed import (
    UnsupportedDistributedRankReduction,
    _real_scalar,
)


def reconstruct_bordered_algebraic_rate(aa, rhs, w, v, keep):
    """Return original-layout PETSc adot and bordered residual diagnostics.

    The caller owns all PETSc resources through its keep cleanup list.
    No FE matrix/vector is gathered on rank zero. Only k coefficients
    of the small border are communicated through PETSc assembly.
    """
    m, n = map(int, aa.getSize())
    if m != n or rhs.getSize() != m or len(w) != len(v):
        raise UnsupportedDistributedRankReduction(
            "Bordered algebraic rate requires square A and matching kernels")
    k = len(v)
    matrix = PETSc.Mat().createAIJ(
        size=(m+k, m+k), nnz=min(m+k, max(24, k+4)),
        comm=aa.getComm())
    keep.append(matrix)
    matrix.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, False)

    # Matrix A: each rank reads only its locally owned original CSR rows.
    lo, hi = map(int, aa.getOwnershipRange())
    rp, ci, data = aa.getValuesCSR()
    for local_row, row in enumerate(range(lo, hi)):
        begin, end = int(rp[local_row]), int(rp[local_row+1])
        if begin < end:
            matrix.setValues(
                [row], np.asarray(ci[begin:end], dtype=PETSc.IntType),
                np.asarray(data[begin:end]))

    # Top-right: W in the algebraic row distribution.
    for j, left in enumerate(w):
        low, high = map(int, left.getOwnershipRange())
        local = np.asarray(left.getArray(readonly=True))
        for row, value in zip(range(low, high), local):
            if value != 0:
                matrix.setValue(int(row), int(m+j), value)

    # Bottom-left: V.T in the algebraic column distribution.
    # These are certified real basis vectors, so transpose is correct.
    for j, right in enumerate(v):
        low, high = map(int, right.getOwnershipRange())
        local = np.asarray(right.getArray(readonly=True))
        cols = np.arange(low, high, dtype=PETSc.IntType)
        if cols.size:
            matrix.setValues([m+j], cols, local)
    matrix.assemble()
    matrix.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, True)

    border_rhs = matrix.createVecLeft()
    keep.append(border_rhs)
    border_rhs.set(0.)
    rlo, rhi = map(int, rhs.getOwnershipRange())
    if rhi > rlo:
        border_rhs.setValues(
            np.arange(rlo, rhi, dtype=PETSc.IntType),
            rhs.getArray(readonly=True))
    border_rhs.assemble()

    solution = matrix.createVecRight()
    keep.append(solution)
    solver = PETSc.KSP().create(comm=aa.getComm())
    keep.append(solver)
    solver.setOptionsPrefix("scrimp_dae_rank_algebraic_border_")
    solver.setOperators(matrix)
    solver.setType(PETSc.KSP.Type.PREONLY)
    solver.getPC().setType(PETSc.PC.Type.LU)
    solver.getPC().setFactorSolverType("mumps")
    solver.setFromOptions()
    solver.solve(border_rhs, solution)
    reason = int(solver.getConvergedReason())
    if reason <= 0:
        raise UnsupportedDistributedRankReduction(
            f"Bordered Jaa MUMPS did not converge: reason={reason}")

    check = matrix.createVecLeft()
    keep.append(check)
    matrix.mult(solution, check)
    check.axpy(-1., border_rhs)
    bordered_defect = float(check.norm())
    scale = max(1., float(border_rhs.norm()))
    if (not np.isfinite(bordered_defect)
            or bordered_defect > 1e-10*scale):
        raise UnsupportedDistributedRankReduction(
            f"Bordered Jaa system residual uncertified: "
            f"{bordered_defect:.9g} (scale={scale:.9g})")

    # Extract the first m unknowns into A's distributed column layout
    # without assuming the bordered KKT and A share ownership ranges.
    adot = aa.createVecRight()
    keep.append(adot)
    adot.set(0.)
    slo, shi = map(int, solution.getOwnershipRange())
    hi = min(shi, m)
    if hi > slo:
        indices = np.arange(slo, hi, dtype=PETSc.IntType)
        adot.setValues(indices, solution.getArray(readonly=True)[:len(indices)])
    adot.assemble()

    original = aa.createVecLeft()
    keep.append(original)
    aa.mult(adot, original)
    original.axpy(-1., rhs)
    original_defect = float(original.norm())
    original_scale = max(1., float(rhs.norm()))
    if (not np.isfinite(original_defect)
            or original_defect > 1e-10*original_scale):
        raise UnsupportedDistributedRankReduction(
            f"Original Jaa algebraic rate reconstruction failed: "
            f"{original_defect:.9g} "
            f"(bordered={bordered_defect:.9g}, "
            f"||rhs||={float(rhs.norm()):.9g}, "
            f"||A||_F={float(aa.norm(PETSc.NormType.FROBENIUS)):.9g})")

    gauge = max(
        (abs(_real_scalar(adot.dot(direction), "bordered right-kernel gauge"))
         for direction in v), default=0.)
    if gauge > 1e-10*max(1., float(adot.norm())):
        raise UnsupportedDistributedRankReduction(
            f"Bordered Jaa right-nullspace gauge uncertified: {gauge:.9g}")

    # Bordered multipliers should vanish when rhs is in range(A).
    multiplier_values = np.zeros(k, dtype=float)
    local_data = solution.getArray(readonly=True)
    for i in range(k):
        gi = m+i
        if slo <= gi < shi:
            multiplier_values[i] = _real_scalar(
                local_data[gi-slo], "bordered incompatibility multiplier")
    multiplier_values = aa.getComm().tompi4py().allreduce(
        multiplier_values, op=MPI.SUM)
    return adot, {
        "backend": "bordered_mumps",
        "matrix_size": m+k,
        "nullity": k,
        "mumps_ksp_reason": reason,
        "mumps_ksp_iterations": int(solver.getIterationNumber()),
        "bordered_residual_l2": bordered_defect,
        "original_algebraic_residual_l2": original_defect,
        "right_gauge_max_abs": gauge,
        "left_incompatibility_multipliers": multiplier_values.tolist(),
    }
