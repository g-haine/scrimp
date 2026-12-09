#!/usr/bin/env python3
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Issue #43: native SLEPc CYCLIC user-EPS setup probe (no physical model).

Run inside Docker /work:
    mpiexec -n 1 python -u sandbox/probe_issue43_user_eps.py

This probes SVD.setCyclicEPS() on a real, singular 4x4 sparse matrix.
Unlike SVD's automatically created EPS, a user-supplied EPS must retain
TARGET_MAGNITUDE and a nonzero shift when SVD.setUp() completes.
Nothing here modifies SCRIMP's initializer or changes rank tolerances.
"""
import argparse

import numpy as np
from petsc4py import PETSc
from slepc4py import SLEPc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shift", type=float, default=0.1)
    args = parser.parse_args()
    if not np.isfinite(args.shift) or args.shift <= 0.:
        parser.error("--shift must be positive and finite")

    a = PETSc.Mat().createAIJ([4, 4], comm=PETSc.COMM_WORLD)
    a.setUp()
    lo, hi = a.getOwnershipRange()
    for i, value in ((0, 2.), (1, 3.)):
        if lo <= i < hi:
            a.setValue(i, i, value)
    a.assemble()

    svd = SLEPc.SVD().create(comm=a.getComm())
    try:
        svd.setOperator(a)
        svd.setOptionsPrefix("scrimp_dae_rank_right_")
        svd.setType(SLEPc.SVD.Type.CYCLIC)
        svd.setWhichSingularTriplets(SLEPc.SVD.Which.SMALLEST)
        svd.setDimensions(nsv=3)
        svd.setTolerances(tol=1e-12, max_it=3000)
        svd.setFromOptions()
        svd.setCyclicExplicitMatrix(True)

        # SLEPc's default CYCLIC setup overrides EPS selection and target.
        # Supplying an external EPS enables its documented 'usereps' path.
        eps = SLEPc.EPS().create(comm=a.getComm())
        try:
            eps.setOptionsPrefix("scrimp_dae_rank_right_svd_cyclic_")
            eps.setType(SLEPc.EPS.Type.KRYLOVSCHUR)
            eps.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
            eps.setTarget(args.shift)
            eps.setDimensions(nev=6)
            eps.setTolerances(tol=1e-12, max_it=3000)
            st = eps.getST()
            st.setType(SLEPc.ST.Type.SINVERT)
            st.setShift(args.shift)
            ksp = st.getKSP()
            ksp.setType(PETSc.KSP.Type.PREONLY)
            pc = ksp.getPC()
            pc.setType(PETSc.PC.Type.LU)
            pc.setFactorSolverType("mumps")
            svd.setCyclicEPS(eps)
        finally:
            # SVD retains its own PETSc reference to this EPS.
            eps.destroy()

        svd.setUp()
        configured = svd.getCyclicEPS()
        st = configured.getST()
        print("=== USER EPS AFTER SVD.setUp() ===", flush=True)
        print("explicit =", svd.getCyclicExplicitMatrix(), flush=True)
        print("which =", configured.getWhichEigenpairs(),
              "TARGET_MAGNITUDE =", SLEPc.EPS.Which.TARGET_MAGNITUDE, flush=True)
        print("target =", configured.getTarget(), flush=True)
        print("ST type =", st.getType(), flush=True)
        print("ST shift =", st.getShift(), flush=True)
        print("EPS requested =", configured.getDimensions()[0], flush=True)

        assert svd.getCyclicExplicitMatrix()
        assert configured.getWhichEigenpairs() == SLEPc.EPS.Which.TARGET_MAGNITUDE
        assert abs(complex(configured.getTarget()) - args.shift) < 1e-14
        assert st.getType() == SLEPc.ST.Type.SINVERT
        assert abs(complex(st.getShift()) - args.shift) < 1e-14
        print("PASS_ISSUE43_USER_EPS_SETUP", flush=True)

        svd.solve()
        reason = int(svd.getConvergedReason())
        count = int(svd.getConverged())
        eps = svd.getCyclicEPS()
        eps_reason = int(eps.getConvergedReason())
        eps_count = int(eps.getConverged())
        print("=== RAW EPS VS FILTERED SVD ===", flush=True)
        print(f"EPS reason={eps_reason} iterations={eps.getIterationNumber()} "
              f"converged={eps_count} requested={eps.getDimensions()[0]}",
              flush=True)
        eigenvalues = []
        for i in range(eps_count):
            value = complex(eps.getEigenvalue(i))
            eigenvalues.append(value)
            print(f"EPS lambda[{i}]={value.real:.17g}{value.imag:+.17g}j",
                  flush=True)
        print(f"SVD reason={reason} iterations={svd.getIterationNumber()} "
              f"converged={count} requested=3", flush=True)
        left, right = a.createVecLeft(), a.createVecRight()
        try:
            for i in range(min(count, 3)):
                sigma = float(svd.getSingularTriplet(i, left, right))
                print(f"SVD sigma[{i}]={sigma:.17g}", flush=True)
        finally:
            left.destroy()
            right.destroy()

        # In CYCLIC, EPS sees eigenvalues of H(A), whereas the SVD
        # wrapper keeps only those with strictly positive real part.
        # This is deliberately a diagnostic, NOT an acceptance gate
        # for zero-singular-value recovery or a production rank test.
        print("EPS positive-real eigenvalues =",
              sum(value.real > 0. for value in eigenvalues), flush=True)
        print("EPS nonpositive-real eigenvalues =",
              sum(value.real <= 0. for value in eigenvalues), flush=True)
        if eps_reason <= 0 or eps_count == 0:
            print("FAIL_ISSUE43_EPS_EIGENPAIRS_UNRESOLVED", flush=True)
            raise SystemExit(2)
        print("PASS_ISSUE43_EPS_EIGENPAIRS_AVAILABLE", flush=True)
        if reason <= 0 or count < 3:
            print("UNRESOLVED_ISSUE43_SVD_TRIPLETS (do not use as nullspace proof)",
                  flush=True)
            raise SystemExit(2)
        print("PASS_ISSUE43_USER_EPS_SOLVE", flush=True)
    finally:
        svd.destroy()
        a.destroy()


if __name__ == "__main__":
    main()
