# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Experimental generic direct Hermitian EPS kernels for issue #43.

This is an OPT-IN spectral alternative to SVD.CYCLIC, not a released
solver. Direct EPS preserves zero eigenvectors of the Hermitian block
operator H(A)=[0 A; A^T 0], which the SVD.CYCLIC wrapper filters out.
The FE matrix and eigenvectors remain sparse/distributed PETSc objects.

A nonzero shift may be supplied explicitly (historical manual behavior)
or selected by SCRIMP_DAE_RANK_EPS_SHIFT=auto. Automatic selection performs
a bounded, spectrum-guided search; the original numerical rank threshold,
kernel certificates, original KKT/IFunction gates and fail-closed behavior
are NEVER relaxed. No model-specific nullity, viscosity or shift is used.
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


class _UnresolvedEPSGap(Exception):
    """A converged EPS target has not YET certified the zero eigenspace.

    In auto mode, even converged eigenpairs may all lie near an overly
    large positive shift, so zero modes remain unseen. Only a retargeted,
    fully certified extraction is acceptable. Actual ambiguous-rank,
    inaccurate-eigenpair and nonconvergence failures still fail closed.
    """
    def __init__(self, eigenvalues, shift, threshold, attempts, gap,
                 reason="no_complete_resolved_gap"):
        self.gap = float(gap)
        self.shift = float(shift)
        self.threshold = float(threshold)
        self.attempts = attempts
        self.reason = str(reason)
        super().__init__(
            "Direct Hermitian EPS lacks a complete resolved gap: "
            f"reason={self.reason}, eigenvalues={eigenvalues}, "
            f"shift={shift:.9g}, threshold={threshold:.9g}, "
            f"attempts={attempts}")


def _eps_auto_next_shift(previous_shift, rank_threshold, observed_gap):
    """Bounded positive-shift continuation, guided by a resolved Ritz gap.

    Probe from 16*threshold; if zero eigenvectors are not isolated,
    reduce to at most half the former shift and a quarter of the
    smallest observed positive/nonzero Ritz magnitude. Never reduce
    the rank threshold itself or move ST toward an unbounded zero.
    Return None when no safely resolvable shift remains.
    """
    threshold = float(rank_threshold)
    shift = float(previous_shift)
    gap = float(observed_gap)
    if (not np.isfinite(shift) or not np.isfinite(threshold)
            or shift <= 0 or threshold <= 0
            or not np.isfinite(gap) or gap < 0):
        raise ValueError("Nonfinite automatic EPS shift-search inputs")
    candidate = shift / 2.
    if gap:
        candidate = min(candidate, gap / 4.)
    # The rank boundary remains >= 10 times farther from a certified
    # positive eigenvalue than a genuine zero by _check_certificate().
    # For AUTO alone, 2*threshold is a numerical shift floor, not a
    # substitute for exact eigenspace and original DAE checks.
    return candidate if candidate > 2. * threshold else None


def _eps_rank_band_status(eigenvalues, threshold, auto):
    """Classify a sampled EPS window without guessing the true nullity.

    'missing_zero_target' is not a rank certificate: no Ritz value
    was classified as zero, but the selected positive target gave only
    nonzero values reaching the rank-ambiguity margin. A smaller shift
    may reach hidden zero modes. This exception is allowed ONLY for
    automatic targeting and MUST be followed by the unchanged full
    certificate. Once even one zero Ritz value appears, any gray-band
    Ritz value is a genuine unresolved rank ambiguity and must FAIL.
    """
    absolute = np.abs(np.asarray(eigenvalues, dtype=float))
    if absolute.size == 0 or not np.all(np.isfinite(absolute)):
        raise ValueError("Invalid Hermitian EPS Ritz window")
    gray = np.any((absolute >= threshold / 10.)
                  & (absolute <= threshold * 10.))
    if not gray:
        return "clear"
    zeros = np.count_nonzero(absolute < threshold)
    if auto and zeros == 0:
        return "missing_zero_target"
    return "ambiguous"


def _direct_eps_nullspaces_at_shift(
        slepc, matrix, norm, cutoff, cap, keep, shift,
        *, allow_missing_zero_retry=False):
    """Compute real left/right EPS null bases at ONE shift, fully certified."""

    from scrimp.utils.rank_reduced_distributed import (
        UnsupportedDistributedRankReduction,
        _realify_null_basis, _certify_null_bases, _check_certificate,
    )

    n = int(matrix.getSize()[0])
    if matrix.getSize() != (n, n):
        raise UnsupportedDistributedRankReduction(
            "Hermitian EPS requires a square algebraic Jacobian")
    threshold = max(1e-13, cutoff * norm)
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
        band_status = _eps_rank_band_status(
            eigenvalues, threshold, allow_missing_zero_retry)
        if band_status == "ambiguous":
            raise UnsupportedDistributedRankReduction(
                f"Direct Hermitian EPS rank ambiguous near cutoff: "
                f"threshold={threshold:.17g}, eigenvalues={eigenvalues}")
        if band_status == "missing_zero_target":
            # The positive shift can be embedded in a dense nonzero
            # cluster. Its Ritz vectors are accurate, yet NO zero mode
            # was actually sampled. Do not equate this with a certified
            # full-rank Jaa, and do not change the rank threshold.
            # First exhaust the original bounded EPS dimension search.
            if requested == _eps_requested_sizes(n, cap)[-1]:
                raise _UnresolvedEPSGap(
                    eigenvalues, shift, threshold, attempts,
                    float(np.min(absolute)),
                    reason="positive_target_missed_zero_eigenspace")
            continue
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
            raise _UnresolvedEPSGap(
                eigenvalues, shift, threshold, attempts, gap)

    if accepted is None:
        raise UnsupportedDistributedRankReduction(
            "Direct Hermitian EPS left/right kernels unresolved")
    return accepted


def direct_eps_nullspaces(slepc, matrix, norm, cutoff, cap, keep):
    """Certified distributed nullspaces with manual or spectrum-guided shift.

    SCRIMP_DAE_RANK_EPS_SHIFT=<float> keeps historical strict manual
    validation (shift > 10*rank_threshold). With '=auto' we start at
    16*rank_threshold, move the target down according to the observed
    Ritz gap, and stop after at most FOUR tested shifts. Neither mode
    changes cutoff, nullity cap, KKT, tangent, or DAE tolerance.
    """
    from scrimp.utils.rank_reduced_distributed import (
        UnsupportedDistributedRankReduction,
    )

    threshold = max(1e-13, cutoff * norm)
    raw = os.environ.get("SCRIMP_DAE_RANK_EPS_SHIFT", "").strip()
    if raw.lower() != "auto":
        shift = eps_shift_option(norm, threshold)
        try:
            result = _direct_eps_nullspaces_at_shift(
                slepc, matrix, norm, cutoff, cap, keep, shift,
                allow_missing_zero_retry=False)
        except _UnresolvedEPSGap as exc:
            raise UnsupportedDistributedRankReduction(str(exc)) from exc
        result["shift_selection"] = {
            "mode": "manual",
            "rank_threshold": float(threshold),
            "attempted_shifts": [float(shift)],
        }
        return result

    # No production/default shift is silently selected. Auto mode is
    # explicitly requested by the caller and is research-only.
    shift = min(16. * threshold, float(norm) / 4.)
    if not np.isfinite(shift) or shift <= 2. * threshold:
        raise UnsupportedDistributedRankReduction(
            "Automatic Hermitian EPS shift search: no safe nonzero "
            f"starting shift; norm={norm:.9g}, threshold={threshold:.9g}")
    history = []
    for trial in range(4):
        try:
            result = _direct_eps_nullspaces_at_shift(
                slepc, matrix, norm, cutoff, cap, keep, shift,
                allow_missing_zero_retry=True)
        except _UnresolvedEPSGap as exc:
            history.append({
                "shift": float(shift),
                "smallest_observed_nonzero": float(exc.gap),
                "eps_attempts": exc.attempts,
                "result": exc.reason,
            })
            next_shift = _eps_auto_next_shift(
                shift, threshold, exc.gap)
            if next_shift is None or trial == 3:
                break
            shift = next_shift
            continue
        result["shift_selection"] = {
            "mode": "auto",
            "rank_threshold": float(threshold),
            "attempted_shifts": [
                item["shift"] for item in history] + [float(shift)],
            "search_history": history,
            "search_trials": len(history) + 1,
        }
        if matrix.getComm().getRank() == 0:
            print(
                "ISSUE43_EPS_AUTO_SHIFT "
                f"selected={shift:.9g} "
                f"threshold={threshold:.9g} "
                f"attempted={result['shift_selection']['attempted_shifts']} "
                f"gap={result['spectral_gap']:.9g}",
                flush=True)
        return result
    raise UnsupportedDistributedRankReduction(
        "Automatic Hermitian EPS shift search FAILED CLOSED: "
        f"threshold={threshold:.9g}, norm={norm:.9g}, "
        f"trials={history}; no certified separation of the zero "
        "eigenspace. The rank threshold and original DAE gates "
        "were not relaxed.")
