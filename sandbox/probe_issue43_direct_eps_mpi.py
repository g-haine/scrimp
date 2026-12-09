#!/usr/bin/env python3
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Issue #43: native MPI 1/2/4 direct-EPS nullspace smoke (synthetic only).

Do not gather FE matrices or PETSc eigenvectors to a single rank.
PETSc MatNest -> distributed AIJ builds H(A)=[0 A; A^T 0].
PETSc VecScatter transfers the two halves of each zero eigenvector
into A's own left/right native distributed Vec layouts.
SCRIMP's shared real Gram-rank and original A/A^T kernel certificates
then validate independent *real* kernels on each MPI rank.

Use: mpiexec -n 1|2|4 python -u sandbox/probe_issue43_direct_eps_mpi.py
The 0.1 interior shift and the expected nullity=2 are TEST DATA ONLY.
This smoke does not claim completeness of arbitrary FE nullspaces.
"""
import numpy as np
from petsc4py import PETSc
from slepc4py import SLEPc

from scrimp.utils.rank_reduced_distributed import (
    _certify_null_bases,
    _realify_null_basis,
)


def _build_operator(case):
    a = PETSc.Mat().createAIJ([4, 4], nnz=2, comm=PETSc.COMM_WORLD)
    a.setUp()
    lo, hi = a.getOwnershipRange()
    entries = [(0, 0, 2.), (1, 1, 3.)]
    if case == "nonnormal":
        entries.append((2, 0, 1.))
    for row, col, value in entries:
        if lo <= row < hi:
            a.setValue(row, col, value)
    a.assemble()
    return a


def _extract_half(eigenvector, a, block_is, side):
    """MPI VecScatter: actual MatNest global block IS -> native A layout.

    MatNest default global block ordering is rank-interleaved in MPI.
    Never assume that left and right halves occupy global [0,n),[n,2n).
    Each block IS lists the locally owned global H(A) indices in its
    native A vector order; convert it to an independent scatter IS.
    """
    result = a.createVecLeft() if side == "left" else a.createVecRight()
    lo, hi = result.getOwnershipRange()
    indices = np.arange(lo, hi, dtype=PETSc.IntType)
    comm = a.getComm()
    block_indices = np.array(block_is.getIndices(), dtype=PETSc.IntType,
                             copy=True)
    if len(block_indices) != len(indices):
        result.destroy()
        raise RuntimeError(
            f"MatNest {side} IS/native A local size disagreement: "
            f"{len(block_indices)} != {len(indices)}")
    if len(block_indices) and (
            np.min(block_indices) < 0
            or np.max(block_indices) >= eigenvector.getSize()):
        result.destroy()
        raise RuntimeError(f"MatNest {side} IS contains invalid H indices")
    source = PETSc.IS().createGeneral(block_indices, comm=comm)
    destination = PETSc.IS().createGeneral(indices, comm=comm)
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



def _classify_cyclic_halves(full_norm, left_norm, right_norm, eigen_defect):
    """Accept only meaningful projected halves of a zero EPS eigenvector.

    H(A)'s nullspace contains exact (w, 0) and (0, v) directions:
    the absent half is roundoff, not an invalid kernel vector.
    Check that distributed scatters conserve the vector's global norm
    before rejecting negligible halves. This is a tiny-probe-specific
    selection threshold; independent Gram and A/A^T checks remain strict.
    """
    values = np.asarray((full_norm, left_norm, right_norm, eigen_defect),
                        dtype=float)
    if (not np.all(np.isfinite(values)) or np.any(values < 0.)
            or full_norm < 1e-12):
        raise RuntimeError(f"Invalid projected EPS norms: {values.tolist()}")
    norm_squared = full_norm**2
    relative_error = abs(left_norm**2 + right_norm**2 - norm_squared) / norm_squared
    if relative_error > 1e-9:
        raise RuntimeError(
            f"Distributed H(A) half scatters do not conserve EPS norm: "
            f"relative_error={relative_error:.9g}")
    # Sub-eigenpair-error components are not independent directions.
    # Also suppress roundoff before normalizing for real Gram rank.
    cutoff = max(1e-10 * full_norm, 10. * eigen_defect)
    use_left, use_right = left_norm > cutoff, right_norm > cutoff
    if not (use_left or use_right):
        raise RuntimeError("Both halves of a normalized zero EPS mode vanished")
    return use_left, use_right, cutoff


def run_case(case):
    rank = PETSc.COMM_WORLD.getRank()
    a = _build_operator(case)
    at = nest = h = eps = None
    keep = []
    try:
        at = a.copy()
        at.transpose()
        nest = PETSc.Mat().createNest([[None, a], [at, None]],
                                      comm=a.getComm())
        nest.assemble()
        _, nest_column_iss = nest.getNestISs()
        # The column block IS indices are in the same global layout as
        # the PETSc eigenvectors of H and preserve native block ordering.
        # Rank-local [0,4),[4,8) offsets are wrong for distributed MatNest.
        h = nest.convert("aij")
        if h.getSize() != (8, 8):
            raise AssertionError(f"Wrong Hermitian shape: {h.getSize()}")

        eps = SLEPc.EPS().create(comm=a.getComm())
        eps.setOperators(h)
        eps.setProblemType(SLEPc.EPS.ProblemType.HEP)
        eps.setOptionsPrefix("scrimp_dae_rank_hermitian_")
        eps.setType(SLEPc.EPS.Type.KRYLOVSCHUR)
        eps.setDimensions(nev=6)
        eps.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
        eps.setTarget(0.1)  # small synthetic spectrum: zero and +/-2,3
        eps.setTolerances(tol=1e-12, max_it=3000)
        st = eps.getST()
        st.setType(SLEPc.ST.Type.SINVERT)
        st.setShift(0.1)
        ksp = st.getKSP()
        ksp.setType(PETSc.KSP.Type.PREONLY)
        pc = ksp.getPC()
        pc.setType(PETSc.PC.Type.LU)
        pc.setFactorSolverType("mumps")
        eps.solve()

        reason = int(eps.getConvergedReason())
        count = int(eps.getConverged())
        if rank == 0:
            print(f"CASE={case} MPI={a.getComm().getSize()} "
                  f"EPS reason={reason} iterations={eps.getIterationNumber()} "
                  f"converged={count}", flush=True)
        if reason <= 0 or count < 6:
            raise RuntimeError(f"Unresolved EPS eigenpairs: reason={reason}, "
                               f"converged={count}")

        x = h.createVecRight()
        hx = h.createVecLeft()
        null_eigenvalues = []
        nonzero_eigenvalues = []
        raw_left, raw_right = [], []
        full_zero_modes = []
        skipped_left = skipped_right = 0
        try:
            for i in range(count):
                lam = complex(eps.getEigenpair(i, x))
                h.mult(x, hx)
                hx.axpy(-lam, x)
                defect = float(hx.norm())
                if (not np.isfinite(defect) or defect > 1e-10
                        or abs(lam.imag) > 1e-10):
                    raise RuntimeError(f"Uncertified EPS eigenpair {i}: "
                                       f"lambda={lam}, defect={defect}")
                if abs(lam) < 1e-9:
                    null_eigenvalues.append(lam)
                    for old_mode in full_zero_modes:
                        overlap = abs(complex(x.dot(old_mode)))
                        if not np.isfinite(overlap) or overlap > 1e-8:
                            raise RuntimeError(
                                f"EPS zero eigenmodes are not orthogonal: "
                                f"overlap={overlap:.9g}")
                    full_zero_modes.append(x.copy())
                    keep.append(full_zero_modes[-1])
                    left = _extract_half(x, a, nest_column_iss[0], "left")
                    keep.append(left)
                    right = _extract_half(x, a, nest_column_iss[1], "right")
                    keep.append(right)
                    left_norm = float(left.norm())
                    right_norm = float(right.norm())
                    use_left, use_right, cutoff = _classify_cyclic_halves(
                        float(x.norm()), left_norm, right_norm, defect)
                    if use_left:
                        raw_left.append(left)
                    else:
                        skipped_left += 1
                    if use_right:
                        raw_right.append(right)
                    else:
                        skipped_right += 1
                    if rank == 0:
                        print(f"  zero mode {i}: left_norm={left_norm:.3e} "
                              f"right_norm={right_norm:.3e} "
                              f"cutoff={cutoff:.3e} "
                              f"kept_left={use_left} kept_right={use_right}",
                              flush=True)
                else:
                    nonzero_eigenvalues.append(lam)
        finally:
            hx.destroy()
            x.destroy()

        if len(null_eigenvalues) != 4 or not nonzero_eigenvalues:
            raise RuntimeError(f"Zero-mode count / spectral gap unresolved: "
                               f"zero={len(null_eigenvalues)}, "
                               f"other={nonzero_eigenvalues}")
        if min(abs(z) for z in nonzero_eigenvalues) <= 1e-8:
            raise RuntimeError("No resolved positive spectral gap")

        if not raw_left or not raw_right:
            raise RuntimeError(
                f"Incomplete cyclic nullspace projection: "
                f"left={len(raw_left)}, right={len(raw_right)}")
        w, lw = _realify_null_basis(raw_left, "left", keep)
        v, rv = _realify_null_basis(raw_right, "right", keep)
        if len(w) != 2 or len(v) != 2:
            raise RuntimeError(f"Expected synthetic nullity 2/2; "
                               f"obtained left={len(w)}, right={len(v)}")
        defects = _certify_null_bases(a, w, v, 1e-10)
        overlap = sum(abs(complex(left.dot(right))) ** 2
                      for left in w for right in v)
        if case == "nonnormal" and not overlap < 1.9:
            raise RuntimeError(f"Left and right nonnormal kernels not "
                               f"distinguished: overlap={overlap}")
        if rank == 0:
            print(f"PASS_ISSUE43_DIRECT_EPS_MPI {case}: "
                  f"MPI={a.getComm().getSize()} "
                  f"left={len(w)} right={len(v)} "
                  f"max_null_defect={max(defects):.3e} "
                  f"left_candidates={lw['candidate_count']} "
                  f"right_candidates={rv['candidate_count']} "
                  f"skipped_zero_halves={skipped_left}/{skipped_right} "
                  f"projector_overlap={overlap:.9g}", flush=True)
    finally:
        for obj in reversed(keep):
            obj.destroy()
        if eps is not None:
            eps.destroy()
        if h is not None:
            h.destroy()
        if nest is not None:
            nest.destroy()
        if at is not None:
            at.destroy()
        a.destroy()


if __name__ == "__main__":
    for case in ("diagonal", "nonnormal"):
        run_case(case)
    if PETSc.COMM_WORLD.getRank() == 0:
        print("PASS_ISSUE43_DIRECT_EPS_MPI_SMOKE "
              f"{PETSc.COMM_WORLD.getSize()}", flush=True)
