# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Experimental generic direct Hermitian EPS kernels for issue #43.

This is an OPT-IN spectral alternative to SVD.CYCLIC, not a released
solver. Direct EPS preserves zero eigenvectors of the Hermitian block
operator H(A)=[0 A; A^T 0], which the SVD.CYCLIC wrapper filters out.
The FE matrix and eigenvectors remain sparse/distributed PETSc objects.

A nonzero shift MUST be supplied explicitly for this experimental
method. Its suitability is checked against the observed positive gap;
there is no physical-model-specific nullity or fixed production shift.
The enclosing rank-reduced solver retains original KKT/IFunction gates.
"""
import os

import numpy as np
from mpi4py import MPI
from petsc4py import PETSc


def eps_shift_option(norm, threshold):
    """Require an explicit, finite spectral shift outside the null band."""
    from scrimp.utils.rank_reduced_distributed import (
        UnsupportedDistributedRankReduction,
    )

    raw = os.environ.get("SCRIMP_DAE_RANK_EPS_SHIFT")
    if raw is None:
        raise UnsupportedDistributedRankReduction(
            "Direct EPS mode requires SCRIMP_DAE_RANK_EPS_SHIFT; "
            "no default numerical spectral shift is assumed")
    try:
        shift = float(raw)
    except ValueError as exc:
        raise UnsupportedDistributedRankReduction(
            "SCRIMP_DAE_RANK_EPS_SHIFT must be a positive finite number"
        ) from exc
    if not np.isfinite(shift) or shift <= 10. * threshold or shift >= max(norm, threshold):
        raise UnsupportedDistributedRankReduction(
            f"Unsafe direct EPS shift {shift:.17g}: require "
            f"10*rank_threshold < shift < ||Jaa||_F; "
            f"threshold={threshold:.17g}, norm={norm:.17g}")
    return shift



def eps_tolerance_option():
    """Choose EPS iteration tolerance, without modifying original DAE gates.

    Some PETSc/SLEPc builds do not import the PETSC_OPTIONS environment
    string into the programmatic EPS options database. The experimental
    SCRIMP prefixed environment option is explicit and reproducible.
    """
    raw = os.environ.get("SCRIMP_DAE_RANK_EPS_TOL", "1e-12")
    try:
        tol = float(raw)
    except ValueError as exc:
        raise ValueError(
            "SCRIMP_DAE_RANK_EPS_TOL must be a finite positive number "
            "in [1e-16, 1e-10]"
        ) from exc
    if not np.isfinite(tol) or not 1e-16 <= tol <= 1e-10:
        raise ValueError(
            "SCRIMP_DAE_RANK_EPS_TOL must be a finite positive number "
            "in [1e-16, 1e-10]"
        )
    return tol


def _scatter_block(eigenvector, matrix, column_is, left):
    """Scatter a MatNest column block using actual parallel global indices."""
    from scrimp.utils.rank_reduced_distributed import (
        UnsupportedDistributedRankReduction,
    )

    result = matrix.createVecLeft() if left else matrix.createVecRight()
    lo, hi = result.getOwnershipRange()
    target_indices = np.arange(lo, hi, dtype=PETSc.IntType)
    source_indices = np.asarray(column_is.getIndices(), dtype=PETSc.IntType)
    # Guard layout errors *collectively*; a rank-local Python exception
    # before VecScatter could otherwise deadlock peers in an MPI call.
    invalid = int(
        source_indices.size != target_indices.size or
        (source_indices.size > 0 and
         (np.min(source_indices) < 0
          or np.max(source_indices) >= eigenvector.getSize())))
    if matrix.getComm().tompi4py().allreduce(invalid, op=MPI.MAX):
        result.destroy()
        raise UnsupportedDistributedRankReduction(
            "Direct EPS MatNest block IS or native layout invalid on an MPI rank")

    comm = matrix.getComm()
    source = PETSc.IS().createGeneral(source_indices, comm=comm)
    destination = PETSc.IS().createGeneral(target_indices, comm=comm)
    scatter = None
    try:
        scatter = PETSc.Scatter().create(eigenvector, source, result, destination)
        scatter.scatter(eigenvector, result,
                        addv=PETSc.InsertMode.INSERT_VALUES,
                        mode=PETSc.ScatterMode.FORWARD)
        return result
    except Exception:
        result.destroy()
        raise
    finally:
        if scatter is not None:
            scatter.destroy()
        destination.destroy()
        source.destroy()


def _projected_halves_are_significant(full_norm, left_norm, right_norm,
                                      eigen_defect):
    """Distinguish a valid pure (w,0)/(0,v) mode from a defective scatter."""
    from scrimp.utils.rank_reduced_distributed import (
        UnsupportedDistributedRankReduction,
    )

    values = np.asarray(
        (full_norm, left_norm, right_norm, eigen_defect), dtype=float)
    if not np.all(np.isfinite(values)) or np.any(values < 0.) or full_norm < 1e-12:
        raise UnsupportedDistributedRankReduction(
            f"Invalid Hermitian EPS eigenvector norms {values.tolist()}")
    norm_error = abs(left_norm**2 + right_norm**2 - full_norm**2) / full_norm**2
    if norm_error > 1e-9:
        raise UnsupportedDistributedRankReduction(
            f"Distributed Hermitian EPS block scatter norm failure: {norm_error:.9g}")
    cutoff = max(1e-10 * full_norm, 10. * eigen_defect)
    left_ok, right_ok = left_norm > cutoff, right_norm > cutoff
    if not (left_ok or right_ok):
        raise UnsupportedDistributedRankReduction(
            "All projected halves of a converged Hermitian zero-mode vanished")
    return left_ok, right_ok


def _eps_requested_sizes(n, cap):
    """Bounded geometric spectral search until zero modes have a positive gap."""
    # Krylov-Schur needs a search subspace larger than nev; avoid
    # requesting all 2*n eigenpairs when testing small algebraic blocks.
    maximum = min(max(1, 2 * n - 1), 2 * cap + 2)
    minimum = min(maximum, 6)
    count = minimum
    result = []
    while True:
        result.append(count)
        if count == maximum:
            break
        count = min(maximum, max(count + 2, 2 * count - 2))
    return result


def direct_eps_nullspaces(slepc, matrix, norm, cutoff, cap, keep):
    """Return left/right distributed PETSc real kernel bases and diagnostics.

    EPS targets a positive nonzero shift inside a *verified* spectral gap.
    A positive eigenvalue must be resolved beyond the detected zero modes;
    the shift must be closer to zero than to that positive eigenvalue.
    Any ambiguous rank, truncated nullspace or unconverged EPS is rejected.
    """
    from scrimp.utils.rank_reduced_distributed import (
        UnsupportedDistributedRankReduction,
        _realify_null_basis, _certify_null_bases, _check_certificate,
    )

    n = int(matrix.getSize()[0])
    if matrix.getSize() != (n, n):
        raise UnsupportedDistributedRankReduction(
            "Hermitian EPS requires a square algebraic Jacobian")
    threshold = max(1e-13, cutoff * norm)
    shift = eps_shift_option(norm, threshold)
    requested_tol = eps_tolerance_option()

    transpose = matrix.copy()
    keep.append(transpose)
    transpose.transpose()
    nest = PETSc.Mat().createNest(
        [[None, matrix], [transpose, None]], comm=matrix.getComm())
    keep.append(nest)
    nest.assemble()
    _, block_columns = nest.getNestISs()
    hermitian = nest.convert("aij")
    keep.append(hermitian)
    if hermitian.getSize() != (2*n, 2*n):
        raise UnsupportedDistributedRankReduction(
            "Hermitian EPS augmented operator has incorrect shape")

    accepted = None
    attempts = []
    for requested in _eps_requested_sizes(n, cap):
        eps = slepc.EPS().create(comm=matrix.getComm())
        keep.append(eps)
        eps.setOperators(hermitian)
        eps.setProblemType(slepc.EPS.ProblemType.HEP)
        eps.setOptionsPrefix("scrimp_dae_rank_hermitian_")
        eps.setType(slepc.EPS.Type.KRYLOVSCHUR)
        eps.setDimensions(nev=requested)
        eps.setWhichEigenpairs(slepc.EPS.Which.TARGET_MAGNITUDE)
        eps.setTarget(shift)
        eps.setTolerances(tol=requested_tol, max_it=3000)
        st = eps.getST()
        st.setType(slepc.ST.Type.SINVERT)
        st.setShift(shift)
        ksp = st.getKSP()
        ksp.setType(PETSc.KSP.Type.PREONLY)
        pc = ksp.getPC()
        pc.setType(PETSc.PC.Type.LU)
        pc.setFactorSolverType("mumps")
        eps.setFromOptions()
        eps.setUp()
        if (eps.getWhichEigenpairs() != slepc.EPS.Which.TARGET_MAGNITUDE
                or abs(complex(eps.getTarget()) - shift) > 1e-12
                or st.getType() != slepc.ST.Type.SINVERT
                or abs(complex(st.getShift()) - shift) > 1e-12):
            raise UnsupportedDistributedRankReduction(
                "Direct EPS target/shift configuration was overridden")

        # Record the *effective* SLEPc tolerance after setFromOptions(),
        # not merely the default specified in source. This distinguishes
        # an ignored PETSC_OPTIONS override from numerical stagnation.
        effective_tol, effective_max_it = eps.getTolerances()
        if not np.isclose(effective_tol, requested_tol, rtol=1e-12, atol=0.):
            raise UnsupportedDistributedRankReduction(
                "SLEPc EPS tolerance overridden by conflicting PETSc "
                f"options: SCRIMP requested {requested_tol:.17g}, "
                f"effective {effective_tol:.17g}")
        eps.solve()
        reason = int(eps.getConvergedReason())
        count = int(eps.getConverged())
        attempts.append({
            "requested": requested, "converged": count,
            "reason": reason, "iterations": int(eps.getIterationNumber()),
            "effective_tol": float(effective_tol),
            "effective_max_it": int(effective_max_it),
        })
        if reason <= 0 or count < requested:
            raise UnsupportedDistributedRankReduction(
                f"Direct Hermitian EPS did not converge: {attempts[-1]}")

        x = hermitian.createVecRight()
        hx = hermitian.createVecLeft()
        eigenvalues = []
        raw_left, raw_right = [], []
        all_zero_modes = []
        skipped_left = skipped_right = 0
        try:
            # Request no more eigenpairs than the bounded nullity window.
            # EPS can report extra converged values; their ordering follows
            # TARGET_MAGNITUDE and is checked below.
            for i in range(min(count, 2*cap+2)):
                lam = complex(eps.getEigenpair(i, x))
                hermitian.mult(x, hx)
                hx.axpy(-lam, x)
                defect = float(hx.norm())
                if (not np.isfinite(lam.real) or not np.isfinite(lam.imag)
                        or not np.isfinite(defect)
                        or abs(lam.imag) > 1e-10
                        or defect > 1e-9 * max(1., norm)):
                    raise UnsupportedDistributedRankReduction(
                        f"Uncertified Hermitian EPS eigenpair {i}: "
                        f"lambda={lam}, defect={defect:.9g}")
                eigenvalues.append(lam.real)
                if abs(lam.real) >= threshold:
                    continue
                # A tiny Ritz value alone is not a certified null mode.
                # Require its *original Hermitian* residual below a
                # fraction of the existing numerical-rank threshold.
                if defect > threshold / 10.:
                    raise UnsupportedDistributedRankReduction(
                        f"Uncertified Hermitian EPS zero mode {i}: "
                        f"defect={defect:.9g}, threshold={threshold:.9g}")

                for previous in all_zero_modes:
                    overlap = float(abs(complex(x.dot(previous))))
                    if not np.isfinite(overlap) or overlap > 1e-8:
                        raise UnsupportedDistributedRankReduction(
                            f"Hermitian EPS zero eigenvectors not orthogonal: "
                            f"{overlap:.9g}")
                clone = x.copy()
                keep.append(clone)
                all_zero_modes.append(clone)
                left = _scatter_block(x, matrix, block_columns[0], left=True)
                right = _scatter_block(x, matrix, block_columns[1], left=False)
                keep.extend((left, right))
                left_ok, right_ok = _projected_halves_are_significant(
                    float(x.norm()), float(left.norm()),
                    float(right.norm()), defect)
                if left_ok:
                    raw_left.append(left)
                else:
                    skipped_left += 1
                if right_ok:
                    raw_right.append(right)
                else:
                    skipped_right += 1
        finally:
            hx.destroy()
            x.destroy()

        absolute = np.abs(np.asarray(eigenvalues, dtype=float))
        if np.any((absolute >= threshold/10.) &
                  (absolute <= threshold*10.)):
            raise UnsupportedDistributedRankReduction(
                f"Direct Hermitian EPS rank ambiguous near cutoff: "
                f"threshold={threshold:.17g}, eigenvalues={eigenvalues}")
        num_zero = int(np.count_nonzero(absolute < threshold))
        if num_zero > 2*cap:
            raise UnsupportedDistributedRankReduction(
                f"Direct Hermitian EPS nullspace exceeds cap={cap}: "
                f"zero_eigenmodes={num_zero}")
        nonzero = [abs(value) for value in eigenvalues
                   if abs(value) > 10. * threshold]
        positive = [value for value in eigenvalues
                    if value > 10. * threshold]
        # An EPS target inside the gap is essential: otherwise modes
        # closest to the target may not include the full zero eigenspace.
        # Check BOTH signs, since H(A) has +/- singular-value pairs.
        gap = min(nonzero, default=0.)
        gap_positive = min(positive, default=0.)
        if (gap > 2. * shift and gap_positive > 2. * shift
                and num_zero % 2 == 0):
            # Now, and only now, is the positive spectral boundary
            # resolved; requesting more when *all* Ritz values are zero
            # is legitimate and must not invoke _check_certificate early.
            _check_certificate(absolute, norm, cutoff, 2*cap)
            w, left_diag = _realify_null_basis(raw_left, "left", keep)
            v, right_diag = _realify_null_basis(raw_right, "right", keep)
            k = num_zero // 2
            if len(w) != k or len(v) != k:
                raise UnsupportedDistributedRankReduction(
                    "Incomplete Hermitian EPS zero eigenspace: "
                    f"eigenmode_count={num_zero}, "
                    f"real_left={len(w)}, real_right={len(v)}")
            defects = _certify_null_bases(
                matrix, w, v, 1e-9 * max(1., norm))
            accepted = {
                "w": w, "v": v, "left_diag": left_diag,
                "right_diag": right_diag, "defects": defects,
                "eigenvalues": eigenvalues, "shift": shift,
                "spectral_gap": gap,
                "skipped_zero_halves_left": skipped_left,
                "skipped_zero_halves_right": skipped_right,
                "attempts": attempts,
            }
            break
        if requested == _eps_requested_sizes(n, cap)[-1]:
            raise UnsupportedDistributedRankReduction(
                f"Direct Hermitian EPS lacks a complete resolved gap: "
                f"eigenvalues={eigenvalues}, shift={shift:.9g}, "
                f"threshold={threshold:.9g}, attempts={attempts}")

    if accepted is None:
        raise UnsupportedDistributedRankReduction(
            "Direct Hermitian EPS left/right kernels unresolved")
    return accepted
