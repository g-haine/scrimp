# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Bounded, serial reference for the rank-reduced DAE initial KKT (#43).

This is deliberately NOT the distributed PETSc/SLEPc implementation.
It is an opt-in, geometry-independent ground truth to qualify the later
MPI solver. Never select it automatically, even for small systems.

Given a semi-explicit DAE, its algebraic Jacobian Jaa may be singular.
With left/right nullspaces W, V, solve the (nd+k)-square reduced system

    [Mdd   Jda V] [xdot] = [bd]
    [W.T Jad  0 ] [eta ]   [W.T ba]

where b=[-F(t,z,0); -partial_t F_a] and k=nullity(Jaa). Recover the
algebraic rates using the Moore-Penrose inverse in its range, then
certify the ORIGINAL, possibly singular KKT residual. Nothing here
changes physical initial differential coefficients.
"""

from dataclasses import dataclass
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


class UnsupportedRankReducedReference(ValueError):
    """The bounded serial reference cannot certify the requested DAE."""


@dataclass(frozen=True)
class ReducedReference:
    matrix: sparse.csc_matrix
    rhs: np.ndarray
    vector: np.ndarray      # original-order [zdot (n), reaction (na)]
    reduced_solution: np.ndarray
    report: dict


def _real(data, title):
    values = np.asarray(data)
    if np.iscomplexobj(values):
        if np.max(np.abs(values.imag), initial=0.) > 1e-11:
            raise UnsupportedRankReducedReference(f"Non-real {title}")
        values = values.real
    values = np.asarray(values, dtype=np.float64)
    if not np.all(np.isfinite(values)):
        raise UnsupportedRankReducedReference(f"Non-finite {title}")
    return values.copy()


def _real_csr(matrix, title):
    if not sparse.issparse(matrix):
        raise TypeError(f"{title} must be a sparse matrix")
    matrix = matrix.tocsr(copy=True)
    matrix.data = _real(matrix.data, title)
    return matrix


def _certified_data(mass, jac, algebraic, rhs, relative_cutoff):
    mass = _real_csr(mass, "mass")
    jac = _real_csr(jac, "Jacobian")
    n = jac.shape[0]
    if n < 2 or jac.shape != (n, n) or mass.shape != (n, n):
        raise UnsupportedRankReducedReference("Incompatible square DAE matrices")
    if n > 2048:
        raise UnsupportedRankReducedReference(
            "Serial reference limited to 2048 DOFs; use distributed backend")
    a = np.asarray(algebraic)
    if (a.ndim != 1 or a.size == 0 or a.dtype.kind not in "iu"
            or a[0] < 0 or a[-1] >= n
            or not np.array_equal(a, np.unique(a))):
        raise UnsupportedRankReducedReference(
            "Algebraic indices must be sorted, unique integers in bounds")
    if a.size > 512:
        raise UnsupportedRankReducedReference(
            "Serial reference limited to 512 algebraic DOFs")
    d = np.setdiff1d(np.arange(n), a)
    if d.size == 0:
        raise UnsupportedRankReducedReference("No differential state")
    b = _real(rhs, "physical initial KKT RHS")
    if b.shape != (n+a.size,):
        raise UnsupportedRankReducedReference("Incompatible physical RHS length")
    if not np.isfinite(relative_cutoff) or not 0 < relative_cutoff < 0.1:
        raise ValueError("Invalid algebraic SVD cutoff")
    algebraic_mass = max(float(np.max(np.abs(mass[a, :].data), initial=0.)),
                         float(np.max(np.abs(mass[:, a].data), initial=0.)))
    if algebraic_mass > 1e-11:
        raise UnsupportedRankReducedReference(
            f"Non-semi-explicit mass: algebraic entry {algebraic_mass:.3g}")
    if np.max(np.abs(b[a]), initial=0.) > 1e-9*max(1., np.linalg.norm(b)):
        raise UnsupportedRankReducedReference(
            "Algebraic state is not projected: nonzero F_a in physical RHS")
    return mass, jac, a.astype(np.int64), d, b, algebraic_mass


def solve_reduced_reference(mass, jac, algebraic, physical_rhs,
                            *, relative_cutoff=1e-10):
    """SciPy serial mathematical reference with full-KKT certificates.

    This is not a PETSc solve and must not be used to claim MPI success.
    In the native opt-in code path, PETSc/MUMPS solves the SAME reduced
    matrix; its result is independently reconstructed and checked.
    """
    mass, jac, a, d, b, mass_error = _certified_data(
        mass, jac, algebraic, physical_rhs, relative_cutoff)
    n, na = jac.shape[0], a.size
    jaa = _real(jac[a, :][:, a].toarray(), "Jaa")
    u, singular, vt = np.linalg.svd(jaa, full_matrices=True)
    cutoff = max(1e-13, relative_cutoff*float(singular[0]) if singular.size else 0.)
    rank = int(np.count_nonzero(singular > cutoff))
    k = na-rank
    # An ambiguous singular value near the threshold is not a rank certificate.
    if singular.size and np.any((singular >= cutoff/10) & (singular <= cutoff*10)):
        raise UnsupportedRankReducedReference("Uncertain Jaa rank near SVD cutoff")
    w = u[:, rank:]
    v = vt[rank:, :].T
    right_err = float(np.linalg.norm(jaa @ v))
    left_err = float(np.linalg.norm(w.T @ jaa))
    jnorm = float(np.linalg.norm(jaa))
    if max(right_err, left_err) > 1e-9*max(1., jnorm):
        raise UnsupportedRankReducedReference("Jaa left/right nullspaces uncertified")
    mdd = mass[d, :][:, d].tocsc()
    jda = jac[d, :][:, a]
    jad = jac[a, :][:, d]
    if k:
        matrix = sparse.bmat([
            [mdd, sparse.csc_matrix(jda @ v)],
            [sparse.csc_matrix(w.T @ jad), sparse.csc_matrix((k, k))],
        ], format="csc")
        reduced_rhs = np.r_[b[d], w.T @ b[n:]]
    else:
        matrix = mdd
        reduced_rhs = b[d].copy()
    try:
        reduced_sol = _real(splu(matrix).solve(reduced_rhs), "reduced solution")
    except RuntimeError as err:
        raise UnsupportedRankReducedReference(
            "Reduced differentiated-constraint KKT is singular") from err
    return reconstruct_reduced_reference(
        mass, jac, a, b, reduced_sol, relative_cutoff=relative_cutoff,
        _precomputed=(matrix, reduced_rhs, u, singular, vt, rank, cutoff,
                      mass_error, right_err, left_err))


def reconstruct_reduced_reference(mass, jac, algebraic, physical_rhs,
                                  reduced_solution, *, relative_cutoff=1e-10,
                                  _precomputed=None):
    """Reconstruct/check an independently computed reduced KKT solution.

    Use this for PETSc/MUMPS output, *not* just the SciPy reference.
    """
    mass, jac, a, d, b, mass_error = _certified_data(
        mass, jac, algebraic, physical_rhs, relative_cutoff)
    n, na = jac.shape[0], a.size
    jaa = _real(jac[a, :][:, a].toarray(), "Jaa")
    if _precomputed is None:
        u, singular, vt = np.linalg.svd(jaa, full_matrices=True)
        cutoff = max(1e-13, relative_cutoff*float(singular[0]) if singular.size else 0.)
        rank = int(np.count_nonzero(singular > cutoff))
        w, v = u[:, rank:], vt[rank:, :].T
        if singular.size and np.any((singular >= cutoff/10) & (singular <= cutoff*10)):
            raise UnsupportedRankReducedReference("Uncertain Jaa rank near SVD cutoff")
        right_err, left_err = float(np.linalg.norm(jaa @ v)), float(np.linalg.norm(w.T @ jaa))
        k = na-rank
        matrix = sparse.bmat([
            [mass[d,:][:,d].tocsc(), sparse.csc_matrix(jac[d,:][:,a] @ v)],
            [sparse.csc_matrix(w.T @ jac[a,:][:,d]), sparse.csc_matrix((k,k))],
        ], format="csc") if k else mass[d,:][:,d].tocsc()
        reduced_rhs = np.r_[b[d], w.T @ b[n:]] if k else b[d].copy()
    else:
        (matrix,reduced_rhs,u,singular,vt,rank,cutoff,mass_error,
         right_err,left_err) = _precomputed
    k = na-rank
    y = _real(reduced_solution, "independent reduced vector")
    if y.shape != (d.size+k,):
        raise UnsupportedRankReducedReference("Reduced solution has wrong size")
    xd, eta = y[:d.size], y[d.size:]
    reaction = vt[rank:, :].T @ eta
    remainder = b[n:]-jac[a,:][:,d] @ xd
    ad = (vt[:rank,:].T @ ((u[:,:rank].T @ remainder)/singular[:rank])
          if rank else np.zeros(na))
    rates = np.zeros(n)
    rates[d] = xd
    rates[a] = ad
    full = np.r_[rates, reaction]
    top = mass@rates + jac[:,a]@reaction-b[:n]
    bottom = jac[a,:]@rates-b[n:]
    full_err = float(np.linalg.norm(np.r_[top,bottom]))
    reduced_err = float(np.linalg.norm(matrix@y-reduced_rhs))
    scale = max(1., float(np.linalg.norm(b)))
    if max(full_err,reduced_err) > 1e-10*scale:
        raise UnsupportedRankReducedReference(
            f"Original KKT not satisfied: full={full_err:.4g} reduced={reduced_err:.4g}")
    report = {
        "backend": "rank_reduced_serial_reference",
        "dofs": n, "differential_dofs": int(d.size),
        "algebraic_dofs": int(na), "rank_jaa": int(rank),
        "nullity_jaa": int(k), "reduced_size": int(matrix.shape[0]),
        "singular_cutoff": float(cutoff),
        "left_null_residual_l2": float(left_err),
        "right_null_residual_l2": float(right_err),
        "algebraic_mass_max_abs": float(mass_error),
        "reduced_residual_l2": reduced_err,
        "original_full_kkt_residual_l2": full_err,
        "differentiated_constraint_residual_l2": float(np.linalg.norm(bottom)),
        "requires_actual_native_ifunction_check": True,
    }
    return ReducedReference(matrix, reduced_rhs, full, y, report)


def serial_petsc_csr(matrix):
    """Read an AIJ matrix on one rank. Absolutely no MPI matrix gathering."""
    if matrix.getComm().getSize() != 1:
        raise UnsupportedRankReducedReference(
            "Serial reference refuses MPI>1; distributed SLEPc backend is pending")
    n,m = map(int,matrix.getSize())
    ptr,cols,vals = matrix.getValuesCSR()
    if len(ptr) != n+1:
        raise UnsupportedRankReducedReference("Unexpected PETSc AIJ CSR row ownership")
    return sparse.csr_matrix((_real(vals,"PETSc matrix"),
                              np.asarray(cols,dtype=np.int64),
                              np.asarray(ptr,dtype=np.int64)), shape=(n,m))


def solve_serial_petsc_mumps(PETSc, reference):
    """Factor a certified reduced matrix with real native PETSc/MUMPS."""
    mat = reference.matrix.tocsr()
    n = mat.shape[0]
    aij = PETSc.Mat().createAIJ(
        size=(n,n),nnz=max(1,int(np.max(np.diff(mat.indptr),initial=1))),
        comm=PETSc.COMM_SELF)
    aij.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, False)
    try:
        for row in range(n):
            p,q=int(mat.indptr[row]),int(mat.indptr[row+1])
            if p<q:
                aij.setValues([row],np.asarray(mat.indices[p:q],dtype=PETSc.IntType),
                              mat.data[p:q])
        aij.assemble()
        rhs,vector=aij.createVecLeft(),aij.createVecRight()
        ksp=PETSc.KSP().create(comm=PETSc.COMM_SELF)
        try:
            rhs.setValues(np.arange(n,dtype=PETSc.IntType),reference.rhs)
            rhs.assemble()
            vector.set(0.)
            ksp.setOperators(aij)
            ksp.setType(PETSc.KSP.Type.PREONLY)
            ksp.getPC().setType(PETSc.PC.Type.LU)
            ksp.getPC().setFactorSolverType('mumps')
            ksp.solve(rhs,vector)
            reason=int(ksp.getConvergedReason())
            if reason<=0:
                raise UnsupportedRankReducedReference(
                    f"PETSc/MUMPS reduced LU did not converge: reason={reason}")
            return (_real(vector.getArray(readonly=True),'native PETSc/MUMPS solution'),
                    reason, int(ksp.getIterationNumber()))
        finally:
            ksp.destroy();vector.destroy();rhs.destroy()
    finally:
        aij.destroy()


def solve_native_serial_reference(PETSc, mass, jac, algebraic, augmented_rhs):
    """Independent PETSc/MUMPS solve and complete native KKT reconstruction.

    This is the opt-in bounded serial reference. The caller must still
    check the *nonlinear* production IFunction and differentiated constraints
    at the candidate initial state before accepting it.
    """
    mm = serial_petsc_csr(mass)
    jj = serial_petsc_csr(jac)
    b = _real(augmented_rhs.getArray(readonly=True), "native KKT right-hand side")
    reference = solve_reduced_reference(mm, jj, algebraic, b)
    solution, ksp_reason, ksp_iterations = solve_serial_petsc_mumps(
        PETSc, reference)
    candidate = reconstruct_reduced_reference(
        mm, jj, algebraic, b, solution)
    relative = float(np.linalg.norm(candidate.vector-reference.vector)
                     / max(1., np.linalg.norm(reference.vector)))
    if relative > 1e-8:
        raise UnsupportedRankReducedReference(
            f"Independent SciPy/PETSc-MUMPS initial rates disagree: {relative:.6g}")
    candidate.report.update({
        "backend": "rank_reduced_serial_mumps_reference",
        "native_mumps_scipy_relative_difference": relative,
        "native_mumps_ksp_reason": ksp_reason,
        "native_mumps_ksp_iterations": ksp_iterations,
        "mpi_qualified": False,
    })
    return candidate
