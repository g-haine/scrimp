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


def assemble_bordered_operator(aa, w, v, keep):
    """Assemble [A W; V.T 0] once, with original MPI-local CSR storage."""
    m, n = map(int, aa.getSize())
    if m != n or len(w) != len(v):
        raise UnsupportedDistributedRankReduction(
            "Bordered algebraic operator requires square A and matching kernels")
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

    return matrix


def factor_bordered_operator(matrix, keep, prefix):
    """One MUMPS LU factorization shared across normal/transpose solves."""
    solver = PETSc.KSP().create(comm=matrix.getComm())
    keep.append(solver)
    solver.setOptionsPrefix(prefix)
    solver.setOperators(matrix)
    solver.setType(PETSc.KSP.Type.PREONLY)
    solver.getPC().setType(PETSc.PC.Type.LU)
    solver.getPC().setFactorSolverType("mumps")
    solver.setFromOptions()
    return solver


def first_algebraic_block(aa, source, left, keep):
    """Extract first m border coordinates into native Jaa row/column layout."""
    m = int(aa.getSize()[0])
    result = aa.createVecLeft() if left else aa.createVecRight()
    keep.append(result)
    result.set(0.)
    slo, shi = map(int, source.getOwnershipRange())
    upper = min(shi, m)
    if upper > slo:
        indices = np.arange(slo, upper, dtype=PETSc.IntType)
        result.setValues(indices, source.getArray(readonly=True)[:len(indices)])
    result.assemble()
    return result


def polish_bordered_null_bases(aa, w, v, keep, *, target=1e-11):
    """Polish both approximate real kernels with the EXISTING bordered LU.

    If A has nullity k, the nonsingular border B=[A W; V.T 0]
    provides exact-kernel candidates by
      B [v_i; mu_i] = [0; e_i], and
      B.T [w_i; nu_i] = [0; e_i].
    A single MUMPS factorization is reused via KSP.solveTranspose.
    Final candidates are reorthonormalized and independently certified
    against ORIGINAL A and A.T before any reduced KKT is assembled.

    This is an opt-in experimental accuracy operation, not a rank detector,
    rank cutoff adjustment, or model-specific correction.
    """
    from scrimp.utils.rank_reduced_distributed import (
        _orthonormalize_null_basis, _certify_null_bases,
    )
    k = len(v)
    if len(w) != k:
        raise UnsupportedDistributedRankReduction(
            "Null polishing requires equal left/right nullities")
    if k == 0:
        return [], [], {
            "backend": "bordered_mumps_polish",
            "nullity": 0, "pre_null_max_defect": 0.,
            "post_null_max_defect": 0.,
            "transpose_solve_used": False,
        }
    if (not np.isfinite(target) or target <= 0):
        raise UnsupportedDistributedRankReduction(
            "Null polishing requires a finite positive defect target")

    def defects(left_basis, right_basis):
        temp_left = aa.createVecLeft()
        temp_right = aa.createVecRight()
        try:
            values = []
            for direction in right_basis:
                aa.mult(direction, temp_left)
                values.append(float(temp_left.norm()))
            for direction in left_basis:
                aa.multTranspose(direction, temp_right)
                values.append(float(temp_right.norm()))
            return values
        finally:
            temp_right.destroy()
            temp_left.destroy()

    before = defects(w, v)
    border = assemble_bordered_operator(aa, w, v, keep)
    solver = factor_bordered_operator(
        border, keep, "scrimp_dae_rank_null_polish_")
    m = int(aa.getSize()[0])
    new_w, new_v = [], []
    bordered_defects = []
    for left, recipient in ((False, new_v), (True, new_w)):
        # In a transpose solve, input/output distributed layouts swap.
        for j in range(k):
            rhs = (border.createVecRight() if left
                   else border.createVecLeft())
            sol = (border.createVecLeft() if left
                   else border.createVecRight())
            keep.extend((rhs, sol))
            rhs.set(0.)
            lo, hi = rhs.getOwnershipRange()
            if lo <= m+j < hi:
                rhs.setValue(m+j, 1.)
            rhs.assemble()
            if left:
                solver.solveTranspose(rhs, sol)
            else:
                solver.solve(rhs, sol)
            reason = int(solver.getConvergedReason())
            if reason <= 0:
                raise UnsupportedDistributedRankReduction(
                    f"Polishing bordered {'transpose' if left else 'normal'} "
                    f"MUMPS did not converge: reason={reason}")
            check = (border.createVecRight() if left
                     else border.createVecLeft())
            try:
                if left:
                    border.multTranspose(sol, check)
                else:
                    border.mult(sol, check)
                check.axpy(-1., rhs)
                defect = float(check.norm())
            finally:
                check.destroy()
            if not np.isfinite(defect) or defect > target:
                raise UnsupportedDistributedRankReduction(
                    f"Uncertified bordered null polishing solve: "
                    f"left={left} i={j} residual={defect:.9g} "
                    f"target={target:.9g}")
            bordered_defects.append(defect)
            recipient.append(first_algebraic_block(aa, sol, left, keep))

    # Polished coordinates satisfy gauge constraints in the OLD
    # approximate bases, not necessarily Euclidean orthonormality.
    # Reuse SCRIMP's two-pass distributed modified Gram-Schmidt.
    _orthonormalize_null_basis(new_v, "polished right")
    _orthonormalize_null_basis(new_w, "polished left")
    after = _certify_null_bases(aa, new_w, new_v, target)
    worst_before = max(before, default=0.)
    worst_after = max(after, default=0.)
    if worst_after > max(1e-14, worst_before * 1.05):
        raise UnsupportedDistributedRankReduction(
            f"Null polishing worsened original residual: "
            f"before={worst_before:.9g} after={worst_after:.9g}")
    return new_w, new_v, {
        "backend": "bordered_mumps_polish",
        "nullity": k,
        "pre_null_max_defect": worst_before,
        "post_null_max_defect": worst_after,
        "bordered_max_defect": max(bordered_defects),
        "target": float(target),
        "transpose_solve_used": True,
    }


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
    matrix = assemble_bordered_operator(aa, w, v, keep)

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
    solver = factor_bordered_operator(
        matrix, keep, "scrimp_dae_rank_algebraic_border_")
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
    adot = first_algebraic_block(aa, solution, False, keep)
    slo, shi = map(int, solution.getOwnershipRange())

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
