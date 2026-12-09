# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Experimental generic MPI/SLEPc rank-reduced initial KKT (#43).

This path never gathers a finite-element matrix to a dense rank-zero array.
SLEPc supplies *independent* right and left nullspaces of nonnormal Jaa;
PETSc/MUMPS solves the differentiated, reduced KKT. All original rates
and reactions are reconstructed in distributed PETSc index layouts.

This is opt-in and is NOT yet natively MPI qualified. It must not be used
in a release or as SCRIMP's automatic fallback. The caller still verifies
its result against the complete original KKT and nonlinear IFunction.
"""

import os
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc


class UnsupportedDistributedRankReduction(ValueError):
    """The native distributed rank and KKT cannot be certified."""


def _real_scalar(value, label):
    z=complex(value)
    if (not np.isfinite(z.real) or not np.isfinite(z.imag)
            or abs(z.imag)>1e-10*max(1.,abs(z.real))):
        raise UnsupportedDistributedRankReduction(f"Non-real or nonfinite {label}")
    return float(z.real)


def rank_options():
    """Conservative, explicit numerical and computational bounds."""
    cap = int(os.environ.get("SCRIMP_DAE_RANK_NULLITY_CAP", "8"))
    cutoff = float(os.environ.get("SCRIMP_DAE_RANK_RELATIVE_CUTOFF", "1e-10"))
    if not 1 <= cap <= 32:
        raise ValueError("SCRIMP_DAE_RANK_NULLITY_CAP must be in [1,32]")
    if not np.isfinite(cutoff) or not 1e-13 <= cutoff <= 1e-5:
        raise ValueError("SCRIMP_DAE_RANK_RELATIVE_CUTOFF must be in [1e-13,1e-5]")
    return cap, cutoff


def index_layout(n, algebraic):
    """Global sorted compact algebraic/differential maps, without FE data."""
    a = np.asarray(algebraic)
    if (a.ndim != 1 or a.size == 0 or a.dtype.kind not in "iu"
            or a[0] < 0 or a[-1] >= n
            or not np.array_equal(a, np.unique(a))):
        raise UnsupportedDistributedRankReduction(
            "Algebraic indices must be sorted, unique integers in bounds")
    d = np.setdiff1d(np.arange(n, dtype=np.int64), a)
    if not d.size:
        raise UnsupportedDistributedRankReduction("Missing differential DOFs")
    return d.astype(np.int64), a.astype(np.int64)


def _check_certificate(singular_values, norm, relative_cutoff, max_nullity):
    """Require a spectral gap on BOTH sides of the numerical-rank cutoff."""
    s = np.asarray(singular_values, dtype=float)
    if not s.size or not np.all(np.isfinite(s)) or np.any(s < 0):
        raise UnsupportedDistributedRankReduction("Unreliable SLEPc singular values")
    threshold = max(1e-13, relative_cutoff*norm)
    if np.any((s >= threshold/10) & (s <= threshold*10)):
        # Never lower the rank cutoff to accept an unreliable SVD.
        # Include the observed smallest triplets for post-mortem checks.
        raise UnsupportedDistributedRankReduction(
            "Jaa rank ambiguous near cutoff: "
            f"threshold={threshold:.17g}, ||Jaa||_F={norm:.17g}, "
            f"singular_values={np.array2string(s, precision=17)}"
        )
    k = int(np.count_nonzero(s < threshold))
    if k > max_nullity or (k == len(s) and len(s) <= max_nullity):
        raise UnsupportedDistributedRankReduction(
            "Jaa nullity not bounded by a resolved positive singular value")
    return k, threshold


def _small_singular_vectors(slepc, op, nsv, prefix, keep):
    """Request and certify the smallest singular directions in parallel."""
    svd = slepc.SVD().create(comm=op.getComm())
    try:
        svd.setOperator(op)
        svd.setOptionsPrefix(prefix)
        # SLEPc's default CROSS SVD diagonalizes A^T A and hence squares
        # the small singular values. Near a genuine nullspace this can
        # create spurious O(sqrt(eps)) singular triplets inside the strict
        # rank-ambiguity band. CYCLIC works with [0 A; A^T 0] instead.
        # Keep the SAME rank cutoff and independent residual certificates.
        svd.setType(slepc.SVD.Type.CYCLIC)
        svd.setWhichSingularTriplets(slepc.SVD.Which.SMALLEST)
        svd.setDimensions(nsv=nsv)
        svd.setTolerances(tol=1e-12, max_it=3000)
        svd.setFromOptions()
        svd.solve()
        reason = int(svd.getConvergedReason())
        nconv = int(svd.getConverged())
        left, right = op.createVecLeft(), op.createVecRight()
        try:
            if reason <= 0 or nconv < nsv:
                # A nonpositive SVD reason is not success, even when SLEPc
                # reports more converged cyclic triplets than requested.
                # Examine the available spectral data without weakening the
                # positive-gap or physical-kernel acceptance certificates.
                available = []
                for i in range(min(nconv, 2 * nsv)):
                    available.append(float(svd.getSingularTriplet(i, left, right)))
                raise UnsupportedDistributedRankReduction(
                    f"SLEPc {prefix}: reason={reason}, "
                    f"iterations={int(svd.getIterationNumber())}, "
                    f"converged={nconv}, requested={nsv}, "
                    f"available_sigmas={np.array2string(np.asarray(available), precision=17)}")
            values = []
            for i in range(nsv):
                sigma = float(svd.getSingularTriplet(i, left, right))
                if not np.isfinite(sigma) or sigma < 0:
                    raise UnsupportedDistributedRankReduction("Nonfinite SLEPc sigma")
                values.append(sigma)
                keep.append(right.copy())
            return np.asarray(values, dtype=float)
        finally:
            right.destroy()
            left.destroy()
    finally:
        svd.destroy()


def _orthonormalize_null_basis(basis, label):
    """Orthonormalize approximate SLEPc kernel vectors using PETSc Vec ops.

    Repeated zero singular values can lead CYCLIC SVD to return vectors
    that have excellent kernel residuals but a nonorthogonal Gram matrix.
    Two modified Gram--Schmidt passes repair a *linearly independent*
    basis without changing its span or gathering distributed FE data.
    Collapse/near dependence is rejected: it is NOT a valid rank proof.
    Caller must independently check the final A*v or A^T*w residuals.
    """
    diagnostics = []
    for i, vector in enumerate(basis):
        initial = float(vector.norm())
        if not np.isfinite(initial) or initial < 1e-12:
            raise UnsupportedDistributedRankReduction(
                f"{label} SLEPc null direction {i} has invalid norm: {initial:.9g}")
        vector.scale(1. / initial)
        for _ in range(2):
            for previous in basis[:i]:
                # PETSc VecDot(x,y) conjugates y, not x. To project
                # the CURRENT vector onto the already-normalized previous
                # vector, the correct order is vector.dot(previous).
                # These are certified *realified* vectors, so coefficients
                # must have no appreciable imaginary component.
                coefficient = _real_scalar(vector.dot(previous),
                                           f"{label} real Gram coefficient")
                vector.axpy(-coefficient, previous)
        remaining = float(vector.norm())
        if not np.isfinite(remaining) or remaining < 1e-8:
            raise UnsupportedDistributedRankReduction(
                f"{label} SLEPc null directions are linearly dependent: "
                f"direction={i}, residual_norm={remaining:.9g}; "
                "the alleged nullity has NOT been certified")
        vector.scale(1. / remaining)
        diagnostics.append({
            "original_norm": initial,
            "independence_ratio": remaining,
        })
    return diagnostics


def _require_real_native_operators(mass, jac):
    """Only real-valued DAEs may use the real-kernel reduced backend.

    PETSc itself can be built with *complex* scalars although the FE
    coefficients are real. SLEPc's eigenvectors can then carry arbitrary
    complex phases; that does not make the original physical operator
    complex. Check the original distributed sparse matrix coefficients,
    never a gathered dense array, before extracting a real kernel basis.
    """
    comm = jac.getComm().tompi4py()
    err = 0.
    scale = 0.
    bad = 0
    for name, matrix in (("mass", mass), ("Jacobian", jac)):
        _, _, data = matrix.getValuesCSR()
        values = np.asarray(data)
        if values.size:
            if not np.all(np.isfinite(values)):
                bad = 1
                continue
            scale = max(scale, float(np.max(np.abs(values))))
            if np.iscomplexobj(values):
                err = max(err, float(np.max(np.abs(values.imag))))
    # Fail collectively: rank-specific Python exceptions here can hang MPI.
    bad = comm.allreduce(bad, op=MPI.MAX)
    err = comm.allreduce(err, op=MPI.MAX)
    scale = comm.allreduce(scale, op=MPI.MAX)
    if bad:
        raise UnsupportedDistributedRankReduction(
            "Non-finite original distributed mass/Jacobian CSR entries")
    if err > 1e-12*max(1., scale):
        raise UnsupportedDistributedRankReduction(
            f"Real-only #43 DAE: imaginary original PETSc coefficient "
            f"{err:.9g} exceeds 1e-12 relative to matrix scale {scale:.9g}")
    return float(err)


def _realify_null_basis(raw_basis, label, keep):
    """Extract an orthonormal *real* kernel basis from CYCLIC SLEPc data.

    For a rank-deficient square A, the cyclic operator [0 A; A^* 0]
    has twice the nullity of A. Consequently, the number of near-zero
    cyclic triplets can exceed the number of linearly independent real
    left/right kernel vectors. Counting near-zero triplets as the rank
    defect is wrong. Instead, form the (small) distributed Gram matrix
    of the real/imaginary parts of the null candidates, and diagonalize
    ONLY this replicated at-most-2*(nullity_cap+1) Gram matrix.

    All finite-element vectors remain distributed PETSc Vecs. The
    eigenvectors of Gram give orthogonal combinations of the actual
    candidates, not an arbitrary number of SLEPc zero triplets. The
    caller still has to certify A*V=0 and A^T*W=0 against original A,
    and subsequently the ORIGINAL augmented KKT/IFunction residual.
    """
    if not raw_basis:
        return [], {"candidate_count": 0, "real_nullity": 0,
                    "gram_eigenvalues": []}
    candidates = []
    ignored = 0
    for source_index, source in enumerate(raw_basis):
        raw_norm = float(source.norm())
        if not np.isfinite(raw_norm) or raw_norm < 1e-12:
            raise UnsupportedDistributedRankReduction(
                f"{label} SLEPc direction {source_index} invalid norm {raw_norm:.9g}")
        # This is rank-local PETSc storage; no global FE data is gathered.
        local = np.array(source.getArray(readonly=True), copy=True)
        for part in (local.real, local.imag):
            candidate = source.copy()
            keep.append(candidate)
            view = candidate.getArray()
            view[:] = part
            # Never keep a borrowed PETSc array view during Vec operations.
            del view
            magnitude = float(candidate.norm())
            if not np.isfinite(magnitude):
                raise UnsupportedDistributedRankReduction(
                    f"{label}: nonfinite real/imag SLEPc component")
            if magnitude < 1e-8 * raw_norm:
                ignored += 1
                continue
            candidate.scale(1. / magnitude)
            candidates.append(candidate)
    if not candidates:
        raise UnsupportedDistributedRankReduction(
            f"{label}: no nonzero real kernel candidates from SLEPc")

    count = len(candidates)
    gram = np.empty((count, count), dtype=np.float64)
    for i, current in enumerate(candidates):
        for j in range(i + 1):
            # PETSc VecDot conjugates the SECOND argument. Both vectors
            # contain *real* coefficients; the imaginary Gram part must
            # therefore be negligible even in complex PETSc builds.
            coefficient = _real_scalar(current.dot(candidates[j]),
                                       f"{label} real candidate Gram")
            gram[i, j] = coefficient
            gram[j, i] = coefficient
    eigenvalues, transform = np.linalg.eigh(gram)
    top = max(0., float(eigenvalues[-1]))
    # This is a rank test of a bounded Gram matrix of vector *candidates*,
    # not a relaxation of the separate SLEPc physical rank cutoff.
    gram_tol = max(1e-12, 1e-10 * top)
    if np.min(eigenvalues) < -1e-9 * max(1., top):
        raise UnsupportedDistributedRankReduction(
            f"{label}: candidate Gram not positive semidefinite")
    if np.any((eigenvalues >= gram_tol / 10) &
              (eigenvalues <= gram_tol * 10)):
        raise UnsupportedDistributedRankReduction(
            f"{label}: ambiguous candidate Gram rank: "
            f"eigenvalues={eigenvalues.tolist()}")
    indices = [i for i in range(count - 1, -1, -1)
               if eigenvalues[i] > gram_tol]
    if not indices or len(indices) > len(raw_basis):
        raise UnsupportedDistributedRankReduction(
            f"{label}: real kernel dimension {len(indices)} incompatible "
            f"with {len(raw_basis)} zero cyclic triplets")
    result = []
    for index in indices:
        vector = candidates[0].copy()
        keep.append(vector)
        vector.scale(0.)
        for coefficient, candidate in zip(transform[:, index], candidates):
            if coefficient:
                vector.axpy(float(coefficient), candidate)
        vector.scale(1. / float(np.sqrt(eigenvalues[index])))
        result.append(vector)
    return result, {
        "raw_cyclic_zero_triplets": len(raw_basis),
        "candidate_count": count,
        "ignored_negligible_components": ignored,
        "real_nullity": len(result),
        "candidate_gram_eigenvalues": list(map(float, eigenvalues)),
        "candidate_gram_rank_threshold": float(gram_tol),
        "cyclic_zero_triplets_overcount": int(len(raw_basis) - len(result)),
    }


def _certify_null_bases(jaa, w, v, atol):
    """Confirm independent left/right kernels AND orthonormality."""
    defects = []
    temp = jaa.createVecLeft()
    adj = jaa.createVecRight()
    try:
        for basis, is_left in ((w, True), (v, False)):
            for i, vector in enumerate(basis):
                if is_left:
                    jaa.multTranspose(vector, adj)
                    defect = float(adj.norm())
                else:
                    jaa.mult(vector, temp)
                    defect = float(temp.norm())
                if defect > atol:
                    raise UnsupportedDistributedRankReduction(
                        f"Jaa {'left' if is_left else 'right'} null direction {i}"
                        f" uncertified: {defect:.6g} > {atol:.6g}")
                defects.append(defect)
                for j, other in enumerate(basis):
                    overlap = float(abs(vector.dot(other) - (1 if i == j else 0)))
                    if overlap > 1e-8:
                        raise UnsupportedDistributedRankReduction(
                            f"SLEPc null vectors not orthonormal: {overlap:.5g}")
    finally:
        adj.destroy()
        temp.destroy()
    return defects


def _certify_real_nullspaces(jaa, sv, st, vv, ww, norm, cutoff, cap, keep):
    """Validate SLEPc spectral gaps, then certify independent real kernels.

    CYCLIC may overcount zero triplets differently for Jaa and Jaa.T.
    Only the realified, operator-certified left/right dimensions must agree.
    """
    kv, threshold = _check_certificate(sv, norm, cutoff, cap)
    kw, _ = _check_certificate(st, norm, cutoff, cap)
    raw_v = [vv[i] for i, value in enumerate(sv) if value < threshold]
    raw_w = [ww[i] for i, value in enumerate(st) if value < threshold]
    w, left_diag = _realify_null_basis(raw_w, 'left', keep)
    v, right_diag = _realify_null_basis(raw_v, 'right', keep)
    if len(v) != len(w):
        raise UnsupportedDistributedRankReduction(
            "Independent real left/right kernel dimensions differ: "
            f"right={len(v)}, left={len(w)}, "
            f"raw CYCLIC zero counts: {kv}/{kw}")
    defects = _certify_null_bases(jaa, w, v, 1e-9 * max(1., norm))
    return w, v, left_diag, right_diag, defects


def _native_b_alg(aa, augmented_rhs, n, na):
    """Distribute the native differentiated algebraic RHS to aa row layout."""
    b = aa.createVecLeft()
    b.set(0.)
    lo, hi = map(int, augmented_rhs.getOwnershipRange())
    selected = np.arange(max(lo,n), min(hi,n+na), dtype=np.int64)
    if selected.size:
        local = augmented_rhs.getArray(readonly=True)
        b.setValues((selected-n).astype(PETSc.IntType), local[selected-lo])
    b.assemble()
    return b


def _form_reduced_kkt(mdd, jda, jad, w, v, augmented_rhs, b_alg, d, n, keep):
    """Assemble K=[Mdd Jda*V; W^T*Jad 0] as distributed AIJ."""
    nd, k = len(d), len(v)
    mat = PETSc.Mat().createAIJ(size=(nd+k, nd+k), nnz=min(nd+k, max(24, k+4)),
                                 comm=mdd.getComm())
    keep.append(mat)
    mat.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, False)
    lo, hi = map(int, mdd.getOwnershipRange())
    rp, ci, vals = mdd.getValuesCSR()
    for loc, row in enumerate(range(lo,hi)):
        p,q=int(rp[loc]),int(rp[loc+1])
        if q>p:
            mat.setValues([row], np.asarray(ci[p:q], dtype=PETSc.IntType),
                          np.asarray(vals[p:q]))
    for i, basis in enumerate(v):
        image = jda.createVecLeft()
        try:
            jda.mult(basis, image)
            ilo, ihi = image.getOwnershipRange()
            for row, value in zip(range(ilo,ihi), image.getArray(readonly=True)):
                if value != 0:
                    mat.setValue(int(row), int(nd+i), value)
        finally:
            image.destroy()
    for i, basis in enumerate(w):
        image = jad.createVecRight()
        try:
            jad.multTranspose(basis, image)
            ilo, ihi = image.getOwnershipRange()
            cols = np.arange(ilo,ihi,dtype=PETSc.IntType)
            if cols.size:
                mat.setValues([nd+i], cols, image.getArray(readonly=True))
        finally:
            image.destroy()
    mat.assemble()
    mat.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, True)
    rhs = mat.createVecLeft()
    keep.append(rhs)
    rhs.set(0.)
    blo,bhi=map(int,augmented_rhs.getOwnershipRange())
    original_owned=d[(d>=blo)&(d<min(bhi,n))]
    if original_owned.size:
        compact=np.searchsorted(d,original_owned)
        rhs.setValues(compact.astype(PETSc.IntType),
                      augmented_rhs.getArray(readonly=True)[original_owned-blo])
    # W.T * b_algebraic: only k global scalars reduce across MPI.
    for i, basis in enumerate(w):
        # VecDot is MPI collective: never put it inside a rank-0 branch.
        coefficient=_real_scalar(basis.dot(b_alg),"left-projected RHS")
        if mat.getComm().getRank() == 0:
            rhs.setValue(nd+i, coefficient)
    rhs.assemble()
    return mat, rhs


def _mumps_solve(kkt, rhs, keep):
    solver = PETSc.KSP().create(comm=kkt.getComm())
    keep.append(solver)
    sol = kkt.createVecRight()
    keep.append(sol)
    solver.setOptionsPrefix("scrimp_dae_rank_kkt_")
    solver.setOperators(kkt)
    solver.setType(PETSc.KSP.Type.PREONLY)
    solver.getPC().setType(PETSc.PC.Type.LU)
    solver.getPC().setFactorSolverType('mumps')
    solver.setFromOptions()
    solver.solve(rhs, sol)
    reason=int(solver.getConvergedReason())
    if reason <= 0:
        raise UnsupportedDistributedRankReduction(
            f"Reduced KKT PETSc/MUMPS did not converge: reason {reason}")
    residual=kkt.createVecLeft()
    try:
        kkt.mult(sol, residual)
        residual.axpy(-1.,rhs)
        defect=float(residual.norm())
        if defect > 1e-10*max(1.,float(rhs.norm())):
            raise UnsupportedDistributedRankReduction(
                f"Reduced native KKT residual {defect:.6g} too large")
    finally:
        residual.destroy()
    return sol, reason, int(solver.getIterationNumber()), defect


def _distributed_rates(mdd, jad, aa, w, v, reduced_solution,
                       b_alg, augmented_rhs, d, a, keep,
                       rate_method="lsqr"):
    """Reconstruct all native rates and multiplier reactions, no gather."""
    n=len(d)+len(a)
    nd,na=len(d),len(a)
    k=len(v)
    ylo,yhi=map(int,reduced_solution.getOwnershipRange())
    yvals=reduced_solution.getArray(readonly=True)
    xdot=mdd.createVecRight()
    keep.append(xdot)
    xdot.set(0.)
    idx=np.arange(ylo,min(yhi,nd),dtype=PETSc.IntType)
    if idx.size:
        xdot.setValues(idx,yvals[:idx.size])
    xdot.assemble()
    # Only k scalar coefficients need cross-rank communication.
    eta=np.zeros(k)
    for i in range(k):
        if ylo <= nd+i < yhi:
            eta[i]=_real_scalar(yvals[nd+i-ylo],"reduced KKT coefficient")
    eta=aa.getComm().tompi4py().allreduce(eta, op=MPI.SUM)
    reactions=aa.createVecRight()
    keep.append(reactions)
    reactions.set(0.)
    for i, basis in enumerate(v):
        reactions.axpy(eta[i],basis)
    # Jaa * a_dot = b_a - Jad * xdot; use LSQR zero guess.
    rhs=b_alg.copy()
    keep.append(rhs)
    product=jad.createVecLeft()
    keep.append(product)
    jad.mult(xdot,product)
    rhs.axpy(-1.,product)
    # Diagnostic of an *approximately* null reaction correction. The
    # native DAE updates z_a by V*eta after solving the reduced KKT.
    # Its linearized algebraic leakage is Jaa*(V*eta), not generally zero
    # in finite precision. Compute with the ORIGINAL distributed Jaa,
    # before the caller checks the full nonlinear IFunction.
    reaction_leak=aa.createVecLeft()
    try:
        aa.mult(reactions,reaction_leak)
        reaction_leak_l2=float(reaction_leak.norm())
    finally:
        reaction_leak.destroy()
    projected=max((abs(_real_scalar(basis.dot(rhs),"algebraic solvability"))
                   for basis in w),default=0.)
    if projected > 1e-9*max(1.,float(rhs.norm())):
        raise UnsupportedDistributedRankReduction(
            f"Differentiated algebraic RHS incompatible with left nullspace: {projected:.6g}")
    rate_report={
        "backend":rate_method,
        "reaction_jaa_leakage_l2":reaction_leak_l2,
        "reaction_coefficient_l2":float(np.linalg.norm(eta)),
        "reaction_correction_l2":float(reactions.norm()),
    }
    if rate_method == "bordered_mumps":
        from scrimp.utils.rank_reduced_algebraic_bordered import (
            reconstruct_bordered_algebraic_rate,
        )
        adot,bordered_report=reconstruct_bordered_algebraic_rate(
            aa,rhs,w,v,keep)
        rate_report.update(bordered_report)
        rate_error=rate_report["original_algebraic_residual_l2"]
    elif rate_method == "lsqr":
        adot=aa.createVecRight()
        keep.append(adot)
        adot.set(0.)
        ksp=PETSc.KSP().create(comm=aa.getComm())
        keep.append(ksp)
        ksp.setOptionsPrefix("scrimp_dae_rank_algebraic_")
        ksp.setOperators(aa)
        ksp.setType(PETSc.KSP.Type.LSQR)
        ksp.getPC().setType(PETSc.PC.Type.NONE)
        ksp.setTolerances(rtol=1e-13,atol=1e-13,max_it=max(2000,10*na))
        ksp.setFromOptions()
        ksp.solve(rhs,adot)
        if int(ksp.getConvergedReason()) <= 0:
            raise UnsupportedDistributedRankReduction(
                f"Algebraic rate LSQR failed: {ksp.getConvergedReason()}")
        # Historical LSQR route retained for controlled comparison.
        for basis in v:
            adot.axpy(-basis.dot(adot),basis)
        check=aa.createVecLeft()
        try:
            aa.mult(adot,check)
            check.axpy(-1.,rhs)
            rate_error=float(check.norm())
        finally:
            check.destroy()
        if rate_error > 1e-10*max(1.,float(rhs.norm())):
            raise UnsupportedDistributedRankReduction(
                f"Original Jaa algebraic rate reconstruction failed: {rate_error:.6g}")
        rate_report.update({
            "ksp_reason":int(ksp.getConvergedReason()),
            "ksp_iterations":int(ksp.getIterationNumber()),
            "original_algebraic_residual_l2":rate_error})
    else:
        raise UnsupportedDistributedRankReduction(
            f"Unknown algebraic rate method {rate_method!r}")
    result=augmented_rhs.duplicate()
    keep.append(result)
    result.set(0.)
    dlo,dhi=xdot.getOwnershipRange()
    dif_compact=np.arange(dlo,dhi,dtype=np.int64)
    if dif_compact.size:
        result.setValues(d[dif_compact].astype(PETSc.IntType),
                         xdot.getArray(readonly=True))
    alo,ahi=adot.getOwnershipRange()
    alg_compact=np.arange(alo,ahi,dtype=np.int64)
    if alg_compact.size:
        result.setValues(a[alg_compact].astype(PETSc.IntType),
                         adot.getArray(readonly=True))
    rlo,rhi=reactions.getOwnershipRange()
    reaction_compact=np.arange(rlo,rhi,dtype=np.int64)
    if reaction_compact.size:
        result.setValues((n+reaction_compact).astype(PETSc.IntType),
                         reactions.getArray(readonly=True))
    result.assemble()
    return result, rate_error, projected, list(map(float,eta)), rate_report


def solve_native_distributed_reduced(PETSc_module, mass, jac, algebraic,
                                     augmented_rhs):
    """Solve sparse rank-deficient #43 initial KKT using MPI/SLEPc.

    Return an object with `vector` (distributed PETSc Vec) and `report`.
    The caller owns `vector` and MUST destroy it on every exit path.
    Everything else created here is destroyed before returning.
    """
    # Imported at the point of explicit use, never at SCRIMP import time.
    from slepc4py import SLEPc

    from dataclasses import dataclass

    @dataclass
    class NativeReduced:
        vector: object
        report: dict

    n=int(jac.getSize()[0])
    d,a=index_layout(n,algebraic)
    if mass.getSize()!=(n,n) or jac.getSize()!=(n,n):
        raise UnsupportedDistributedRankReduction("Non-square DAE operators")
    if augmented_rhs.getSize()!=n+len(a):
        raise UnsupportedDistributedRankReduction("Wrong original KKT RHS size")
    cap, cutoff=rank_options()
    imaginary_operator_max=_require_real_native_operators(mass, jac)
    keep=[]
    exported=None
    try:
        lo,hi=jac.getOwnershipRange()
        index_d=PETSc.IS().createGeneral(
            d[(d>=lo)&(d<hi)].astype(PETSc.IntType),comm=jac.getComm())
        index_a=PETSc.IS().createGeneral(
            a[(a>=lo)&(a<hi)].astype(PETSc.IntType),comm=jac.getComm())
        keep.extend((index_d,index_a))
        aa=jac.createSubMatrix(index_a,index_a)
        mdd=mass.createSubMatrix(index_d,index_d)
        jda=jac.createSubMatrix(index_d,index_a)
        jad=jac.createSubMatrix(index_a,index_d)
        keep.extend((aa,mdd,jda,jad))
        norm=float(aa.norm(PETSc.NormType.FROBENIUS))
        threshold=max(1e-13,cutoff*norm)
        spectral_engine=os.environ.get(
            "SCRIMP_DAE_RANK_SPECTRAL_ENGINE", "svd").strip().lower()
        if spectral_engine not in ("svd", "eps"):
            raise UnsupportedDistributedRankReduction(
                "SCRIMP_DAE_RANK_SPECTRAL_ENGINE must be 'svd' or 'eps'")
        eps_diagnostics={}
        sv=st=np.asarray([],dtype=float)
        if spectral_engine == "eps":
            # The direct Hermitian eigensolver preserves *zero* eigenmodes,
            # which SVD.CYCLIC can filter. Unlike the historic SVD mode,
            # a manual or explicitly requested automatic nonzero shift
            # is required and independently certified.
            from scrimp.utils.rank_reduced_hermitian_eps import (
                direct_eps_nullspaces,
            )
            eps_diagnostics=direct_eps_nullspaces(
                SLEPc,aa,norm,cutoff,cap,keep)
            w=eps_diagnostics["w"]
            v=eps_diagnostics["v"]
            left_orthogonalization=eps_diagnostics["left_diag"]
            right_orthogonalization=eps_diagnostics["right_diag"]
            null_defects=eps_diagnostics["defects"]
        else:
            at=aa.copy()
            at.transpose()
            keep.append(at)
            # Preserve the historical SVD backend until EPS is qualified
            # on a real model, and ultimately against the serial oracle.
            nsv=min(len(a),cap+1)
            vv=[]
            ww=[]
            try:
                sv=_small_singular_vectors(SLEPc,aa,nsv,'scrimp_dae_rank_right_',vv)
                st=_small_singular_vectors(SLEPc,at,nsv,'scrimp_dae_rank_left_',ww)
            finally:
                keep.extend(vv)
                keep.extend(ww)
            w,v,left_orthogonalization,right_orthogonalization,null_defects = (
                _certify_real_nullspaces(aa,sv,st,vv,ww,norm,cutoff,cap,keep))
        polish_report={"enabled":False}
        if spectral_engine == "eps":
            null_polish=os.environ.get(
                "SCRIMP_DAE_RANK_NULL_POLISH","0").strip()
            if null_polish not in ("0","1"):
                raise UnsupportedDistributedRankReduction(
                    "SCRIMP_DAE_RANK_NULL_POLISH must be 0 or 1")
            if null_polish == "1":
                # Preserve already very accurate EPS kernels; polishing
                # is a targeted accuracy repair, not an obligatory extra
                # factorization (nor a change to previously qualified runs).
                pre=max(null_defects,default=0.)
                if pre <= 1e-12:
                    polish_report={
                        "enabled":True, "skipped":"already_precise",
                        "pre_null_max_defect":pre,
                        "post_null_max_defect":pre,
                        "bordered_max_defect":0.,
                    }
                else:
                    from scrimp.utils.rank_reduced_algebraic_bordered import (
                        polish_bordered_null_bases,
                    )
                    w,v,polish_report=polish_bordered_null_bases(
                        aa,w,v,keep)
                    polish_report["enabled"]=True
                    null_defects=_certify_null_bases(aa,w,v,1e-11)
                if jac.getComm().getRank() == 0:
                    print(
                        "ISSUE43_EPS_POLISH "
                        f"nullity={len(v)} "
                        f"mode={polish_report.get('skipped','bordered_mumps')} "
                        f"pre_null_max_defect="
                        f"{polish_report['pre_null_max_defect']:.9g} "
                        f"post_null_max_defect="
                        f"{polish_report['post_null_max_defect']:.9g} "
                        f"bordered_max_defect="
                        f"{polish_report.get('bordered_max_defect',0.):.9g}",
                        flush=True,
                    )
        if spectral_engine == "eps" and jac.getComm().getRank() == 0:
            print(
                "ISSUE43_EPS_SPECTRAL "
                f"nullity={len(v)} Jaa_size={len(a)} "
                f"gap={eps_diagnostics['spectral_gap']:.9g} "
                f"shift={eps_diagnostics['shift']:.9g} "
                f"null_max_defect={max(null_defects,default=0.):.9g} "
                f"attempts={eps_diagnostics['attempts']}",
                flush=True,
            )
        b_alg=_native_b_alg(aa,augmented_rhs,n,len(a))
        keep.append(b_alg)
        reduced,rhs=_form_reduced_kkt(
            mdd,jda,jad,w,v,augmented_rhs,b_alg,d,n,keep)
        solution,reason,its,kkt_defect=_mumps_solve(reduced,rhs,keep)
        if spectral_engine == "eps" and jac.getComm().getRank() == 0:
            print(
                f"ISSUE43_EPS_REDUCED_KKT size={len(d)+len(v)} "
                f"residual={kkt_defect:.9g} mumps_reason={reason}",
                flush=True,
            )
        rate_method=os.environ.get(
            "SCRIMP_DAE_RANK_ALGEBRAIC_RATE_SOLVER",
            "bordered_mumps" if spectral_engine == "eps" else "lsqr",
        ).strip().lower()
        if rate_method not in ("lsqr", "bordered_mumps"):
            raise UnsupportedDistributedRankReduction(
                "SCRIMP_DAE_RANK_ALGEBRAIC_RATE_SOLVER must be "
                "lsqr or bordered_mumps")
        result,rate_error,projected,eta,rate_report=_distributed_rates(
            mdd,jad,aa,w,v,solution,b_alg,augmented_rhs,d,a,keep,
            rate_method=rate_method)
        if spectral_engine == "eps" and jac.getComm().getRank() == 0:
            print(
                "ISSUE43_EPS_REACTION "
                f"eta_l2={rate_report['reaction_coefficient_l2']:.9g} "
                f"correction_l2={rate_report['reaction_correction_l2']:.9g} "
                f"original_Jaa_correction_l2="
                f"{rate_report['reaction_jaa_leakage_l2']:.9g} "
                f"algebraic_rate_residual_l2={rate_error:.9g}",
                flush=True,
            )
        # Complete original unreduced residual is mandatory, including
        # the algebraic differentiated block, even though its KKT is singular.
        # Reuse the caller's original KKT constructor (native distributed AIJ)
        # for independent original-matrix verification after return.
        report={
            'backend':(
                'rank_reduced_distributed_hermitian_eps_mumps_experimental'
                if spectral_engine == 'eps'
                else 'rank_reduced_distributed_slepc_mumps_experimental'),
            'spectral_engine':spectral_engine,
            'mpi_ranks':int(jac.getComm().getSize()),
            'dofs':n,'differential_dofs':len(d),'algebraic_dofs':len(a),
            'rank_jaa':len(a)-len(v),'nullity_jaa':len(v),
            'reduced_size':len(d)+len(v),
            'singular_cutoff':threshold,
            'smallest_right_singular_values':list(map(float,sv)),
            'smallest_left_singular_values':list(map(float,st)),
            'hermitian_eps_eigenvalues':eps_diagnostics.get('eigenvalues',[]),
            'hermitian_eps_shift':eps_diagnostics.get('shift'),
            'hermitian_eps_first_positive_gap':eps_diagnostics.get('spectral_gap'),
            'hermitian_eps_attempts':eps_diagnostics.get('attempts',[]),
            'hermitian_eps_shift_selection':eps_diagnostics.get(
                'shift_selection'),
            'nullspace_residuals':null_defects,
            'nullspace_polishing':polish_report,
            'imaginary_original_operator_max_abs':imaginary_operator_max,
            'left_nullspace_orthogonalization':left_orthogonalization,
            'right_nullspace_orthogonalization':right_orthogonalization,
            'reduced_residual_l2':kkt_defect,
            'algebraic_rate_residual_l2':rate_error,
            'algebraic_rate_solver':rate_method,
            'algebraic_rate_solver_diagnostics':rate_report,
            'algebraic_rhs_left_projection':projected,
            'reaction_eta':eta,
            'native_mumps_ksp_reason':reason,
            'native_mumps_ksp_iterations':its,
            'requires_original_kkt_and_ifunction_check':True,
            'mpi_qualified':False,
        }
        exported=result
        keep.remove(result)
        return NativeReduced(exported, report)
    finally:
        for obj in reversed(keep):
            obj.destroy()
