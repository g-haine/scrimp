#!/usr/bin/env python3
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Issue #43: direct Hermitian EPS nullspace probe, intentionally MPI=1 only.

This probes sparse H(A) = [0 A; A^T 0] from PETSc MatNest converted to AIJ.
It bypasses SVD.CYCLIC, which discards zero EPS eigenvalues. Unlike the
generic distributed backend, this *tiny synthetic probe* may inspect all
eight coefficients to demonstrate that the zero eigenspace contains the
independent left/right real kernels. It never gathers a physical FE vector.
"""
import numpy as np
from petsc4py import PETSc
from slepc4py import SLEPc


def real_candidate_rank(values):
    """Rank of real/imaginary parts of small synthetic mode projections."""
    candidates = []
    for z in values:
        for part in (np.asarray(z).real, np.asarray(z).imag):
            if np.linalg.norm(part) > 1e-10:
                candidates.append(part)
    if not candidates:
        return 0
    s = np.linalg.svd(np.stack(candidates, axis=1),
                      compute_uv=False)
    return int(np.count_nonzero(s > max(1e-12, 1e-9*s[0])))


def main():
    if PETSc.COMM_WORLD.getSize() != 1:
        raise RuntimeError("Probe is serial-only; not a distributed qualifier")

    diag = np.array([2., 3., 0., 0.])
    n = len(diag)
    a = PETSc.Mat().createAIJ([n, n], nnz=1, comm=PETSc.COMM_WORLD)
    a.setUp()
    at = nest = h = None
    eps = None
    try:
        for i, d in enumerate(diag):
            if d != 0.:
                a.setValue(i, i, d)
        a.assemble()
        at = a.copy()
        at.transpose()
        nest = PETSc.Mat().createNest(
            [[None, a], [at, None]], comm=a.getComm())
        nest.assemble()
        h = nest.convert("aij")
        print("H(A) shape =", h.getSize(), "type =", h.getType(),
              flush=True)
        assert h.getSize() == (2*n, 2*n)

        eps = SLEPc.EPS().create(comm=a.getComm())
        eps.setOperators(h)
        eps.setProblemType(SLEPc.EPS.ProblemType.HEP)
        eps.setOptionsPrefix("scrimp_dae_rank_hermitian_")
        eps.setType(SLEPc.EPS.Type.KRYLOVSCHUR)
        eps.setDimensions(nev=6)
        eps.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
        eps.setTarget(0.1)  # probe only: 0 < 0.1 < sigma_min^+(A) = 2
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
        print(f"EPS reason={reason} iterations={eps.getIterationNumber()} "
              f"converged={count}", flush=True)
        if reason <= 0 or count < 6:
            raise RuntimeError("EPS did not certify the requested eigenpairs")

        x = h.createVecRight()
        hx = h.createVecLeft()
        zero_modes = []
        nonzero_eigenvalues = []
        try:
            for i in range(count):
                lam = complex(eps.getEigenpair(i, x))
                h.mult(x, hx)
                hx.axpy(-lam, x)
                defect = float(hx.norm())
                print(f"lambda[{i}]={lam.real:.17g}{lam.imag:+.2e}j, "
                      f"||Hx-lambda*x||={defect:.3e}", flush=True)
                if defect > 1e-10 or abs(lam.imag) > 1e-10:
                    raise RuntimeError(f"Uncertified Hermitian EPS eigenpair {i}")
                if abs(lam) < 1e-9:
                    # Only eight synthetic coefficients, MPI=1. The
                    # production method must retain distributed PETSc Vecs.
                    zero_modes.append(np.array(x.getArray(readonly=True),
                                               copy=True))
                else:
                    nonzero_eigenvalues.append(lam.real)
        finally:
            hx.destroy()
            x.destroy()

        if len(zero_modes) != 4 or not nonzero_eigenvalues:
            raise RuntimeError(
                f"Unresolved cyclic zero multiplicity or positive gap: "
                f"zero_modes={len(zero_modes)}, rest={nonzero_eigenvalues}")
        left_rank = real_candidate_rank([mode[:n] for mode in zero_modes])
        right_rank = real_candidate_rank([mode[n:] for mode in zero_modes])
        print(f"Real independent left/right ranks: {left_rank}/{right_rank}",
              flush=True)
        if (left_rank, right_rank) != (2, 2):
            raise RuntimeError("Incorrect realified left/right nullspaces")
        for mode in zero_modes:
            if (np.linalg.norm(diag*mode[:n]) > 1e-10
                    or np.linalg.norm(diag*mode[n:]) > 1e-10):
                raise RuntimeError("Failed original A/A^T kernel certificate")
        print("PASS_ISSUE43_DIRECT_EPS_ZERO_EIGENSPACE", flush=True)
        print("PASS_ISSUE43_DIRECT_EPS_LEFT_RIGHT_KERNELS", flush=True)
    finally:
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
    main()
