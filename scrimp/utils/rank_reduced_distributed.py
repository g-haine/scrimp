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
        if int(svd.getConvergedReason()) <= 0 or svd.getConverged() < nsv:
            raise UnsupportedDistributedRankReduction(
                f"SLEPc {prefix}: only {svd.getConverged()} of {nsv} smallest triplets converged")
        left, right = op.createVecLeft(), op.createVecRight()
        try:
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
    """Certified real kernel basis from complex-phase SLEPc CYCLIC vectors.

    For a *real* matrix, the real and imaginary parts of any exact
    complex null vector are themselves real null vectors. SLEPc/CYCLIC
    returns complex vectors with arbitrary phases and may mix the zero
    singular subspace; take the real and imaginary parts in distributed
    PETSc vectors and perform two-pass real modified Gram--Schmidt.
    Retain exactly k independent real directions for k zero singular
    values; reject incomplete or overcomplete bases rather than hiding
    a failed rank certificate. The caller must then independently
    verify A*V=0 or A^T*W=0 against the ORIGINAL PETSc operator.
    """
    expected = len(raw_basis)
    basis = []
    diagnostics = []
    for i, source in enumerate(raw_basis):
        raw_norm = float(source.norm())
        if not np.isfinite(raw_norm) or raw_norm < 1e-12:
            raise UnsupportedDistributedRankReduction(
                f"{label} SLEPc direction {i} has invalid norm={raw_norm:.9g}")
        local = np.asarray(source.getArray(readonly=True)).copy()
        for part in ("real", "imag"):
            candidate = source.copy()
            keep.append(candidate)
            # Touch *only rank-local* PETSc array storage. No MPI gather.
            values = candidate.getArray()
            values[:] = local.real if part == "real" else local.imag
            magnitude = float(candidate.norm())
            if not np.isfinite(magnitude):
                raise UnsupportedDistributedRankReduction(
                    f"Non-finite {label} {part} part for SLEPc direction {i}")
            # Ignore a numerically absent component (e.g. a real vector
            # stored in complex PETSc scalars with 1e-15j roundoff).
            if magnitude < 1e-8 * raw_norm:
                continue
            candidate.scale(1. / magnitude)
            for _ in range(2):
                for previous in basis:
                    coefficient = _real_scalar(candidate.dot(previous),
                                               f"{label} real Gram coefficient")
                    candidate.axpy(-coefficient, previous)
            independence = float(candidate.norm())
            if not np.isfinite(independence):
                raise UnsupportedDistributedRankReduction(
                    f"Non-finite real-basis independence for {label} {i}")
            if independence < 1e-8:
                continue
            if len(basis) >= expected:
                raise UnsupportedDistributedRankReduction(
                    f"{label} SLEPc nullspace has more than {expected} "
                    "independent real directions: rank certificate inconsistent")
            candidate.scale(1. / independence)
            basis.append(candidate)
            diagnostics.append({
                "source_index": i, "component": part,
                "component_norm": magnitude,
                "independence_ratio": independence,
            })
    if len(basis) != expected:
        raise UnsupportedDistributedRankReduction(
            f"{label} SLEPc nullspace supplies {len(basis)} independent "
            f"real directions, but the spectral nullity is {expected}")
    return basis, diagnostics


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
                       b_alg, augmented_rhs, d, a, keep):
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
    projected=max((abs(_real_scalar(basis.dot(rhs),"algebraic solvability"))
                   for basis in w),default=0.)
    if projected > 1e-9*max(1.,float(rhs.norm())):
        raise UnsupportedDistributedRankReduction(
            f"Differentiated algebraic RHS incompatible with left nullspace: {projected:.6g}")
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
    # Explicitly choose the nullspace-orthogonal gauge.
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
    return result, rate_error, projected, list(map(float,eta))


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
        at=aa.copy()
        at.transpose()
        keep.append(at)
        norm=float(aa.norm(PETSc.NormType.FROBENIUS))
        threshold=max(1e-13,cutoff*norm)
        # Request one *resolved nonzero* value beyond all possible zeros.
        nsv=min(len(a),cap+1)
        vv=[]
        ww=[]
        try:
            sv=_small_singular_vectors(SLEPc,aa,nsv,'scrimp_dae_rank_right_',vv)
            st=_small_singular_vectors(SLEPc,at,nsv,'scrimp_dae_rank_left_',ww)
        finally:
            # Even a partially converged second SVD must not leak
            # distributed PETSc vectors from the first SVD.
            keep.extend(vv)
            keep.extend(ww)
        kv,_=_check_certificate(sv,norm,cutoff,cap)
        kw,_=_check_certificate(st,norm,cutoff,cap)
        if kv!=kw:
            raise UnsupportedDistributedRankReduction(
                f"Left/right SLEPc nullities differ: {kw} != {kv}")
        raw_v=[vv[i] for i,value in enumerate(sv) if value<threshold]
        raw_w=[ww[i] for i,value in enumerate(st) if value<threshold]
        # SLEPc CYCLIC can return COMPLEX nullspace vectors for a real
        # operator. Their arbitrary phases/mixing must not make the real
        # physical DAE's KKT complex. Realify left/right bases separately;
        # this also reorthogonalizes repeated zero singular subspaces.
        w,left_orthogonalization=_realify_null_basis(raw_w, 'left', keep)
        v,right_orthogonalization=_realify_null_basis(raw_v, 'right', keep)
        null_defects=_certify_null_bases(aa,w,v,1e-9*max(1.,norm))
        b_alg=_native_b_alg(aa,augmented_rhs,n,len(a))
        keep.append(b_alg)
        reduced,rhs=_form_reduced_kkt(
            mdd,jda,jad,w,v,augmented_rhs,b_alg,d,n,keep)
        solution,reason,its,kkt_defect=_mumps_solve(reduced,rhs,keep)
        result,rate_error,projected,eta=_distributed_rates(
            mdd,jad,aa,w,v,solution,b_alg,augmented_rhs,d,a,keep)
        # Complete original unreduced residual is mandatory, including
        # the algebraic differentiated block, even though its KKT is singular.
        # Reuse the caller's original KKT constructor (native distributed AIJ)
        # for independent original-matrix verification after return.
        report={
            'backend':'rank_reduced_distributed_slepc_mumps_experimental',
            'mpi_ranks':int(jac.getComm().getSize()),
            'dofs':n,'differential_dofs':len(d),'algebraic_dofs':len(a),
            'rank_jaa':len(a)-len(v),'nullity_jaa':len(v),
            'reduced_size':len(d)+len(v),
            'singular_cutoff':threshold,
            'smallest_right_singular_values':list(map(float,sv)),
            'smallest_left_singular_values':list(map(float,st)),
            'nullspace_residuals':null_defects,
            'imaginary_original_operator_max_abs':imaginary_operator_max,
            'left_nullspace_orthogonalization':left_orthogonalization,
            'right_nullspace_orthogonalization':right_orthogonalization,
            'reduced_residual_l2':kkt_defect,
            'algebraic_rate_residual_l2':rate_error,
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
