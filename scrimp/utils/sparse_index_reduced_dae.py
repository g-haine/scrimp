# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
#
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Sparse/MPI index-one/two DAE initialization via a differentiated KKT.

This backend requires only the actual PETSc IFunction F(t,z,zdot),
its instantaneous (linearized) stiffness J=dF(t,z,0)/dz, and mass M.
No FE basis, physical control law, or multiplier name is encoded.

For differential/algebraic indices (d,a), after native projection
F_a(t0,z0,0)=0 with z_d held *bitwise fixed*, the sparse augmented
operator is

    [ M        J[:,a] ] [ zdot  ] = [ -F(t0,z0,0) ]
    [ J[a,:]       0 ] [ delta ]   [ -d_t F_a       ]

where delta is an algebraic correction in the (possibly singular)
nullspace of J[a,a]. The top algebraic rows enforce J[a,a] delta=0;
the bottom rows enforce the differentiated algebraic constraints.
This is equivalent to left/right-nullspace reduction when regular.
We use PETSc distributed AIJ and KSP LSQR, never global dense SVD.

Acceptance always verifies the ORIGINAL nonlinear IFunction and
the algebraic derivative constraints on the corrected initial state.
A singular KKT solution with an inconsistent residual is rejected.
This is not a general higher-index DAE method: second and higher
constraint differentiations are not silently inferred or claimed.
"""

import os
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc

from scrimp.utils.dae_initialization import (
    _intervals,
    _options,
    InconsistentDAEInitialData,
)


class UnsupportedSparseAlgebraicDAE(ValueError):
    """The currently qualified sparse index-one/two algorithm cannot apply."""


def _check_real(vector, label):
    values = np.asarray(vector)
    if np.iscomplexobj(values):
        if float(np.max(np.abs(values.imag), initial=0.)) > 1e-11:
            raise UnsupportedSparseAlgebraicDAE(
                f"{label} contains non-negligible imaginary coefficients"
            )
        values = values.real
    values = np.asarray(values, dtype=np.float64).copy()
    if not np.all(np.isfinite(values)):
        raise UnsupportedSparseAlgebraicDAE(f"Nonfinite {label}")
    return values


def _build_augmented_csr(mass, jac, algebraic, *, nz_hint=24):
    """Build distributed sparse [M, J[:,a]; J[a,:], 0] without gathering.

    Each rank inserts only the native PETSc matrix rows it owns. The
    augmented row distribution can differ; PETSc's off-process stash
    handles that redistribution during MatAssembly.
    """
    n = int(jac.getSize()[0])
    if jac.getSize() != (n, n) or mass.getSize() != (n, n):
        raise ValueError("DAE mass/tangent sizes are inconsistent")
    na = len(algebraic)
    ordinal = np.full(n, -1, dtype=np.int64)
    ordinal[algebraic] = np.arange(na, dtype=np.int64)
    begin, end = map(int, jac.getOwnershipRange())
    if mass.getOwnershipRange() != (begin, end):
        raise ValueError("Mass/tangent MPI ownership differs")
    mptr, mcols, mvals = mass.getValuesCSR()
    jptr, jcols, jvals = jac.getValuesCSR()
    if len(mptr) != end - begin + 1 or len(jptr) != end - begin + 1:
        raise ValueError("Native PETSc CSR row ownership mismatch")
    out = PETSc.Mat().createAIJ(
        size=(n + na, n + na), nnz=nz_hint, comm=jac.getComm()
    )
    out.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, False)
    try:
        for local, row in enumerate(range(begin, end)):
            mi, mj = int(mptr[local]), int(mptr[local+1])
            ji, jj = int(jptr[local]), int(jptr[local+1])
            mc = np.asarray(mcols[mi:mj], dtype=PETSc.IntType)
            mv = np.asarray(mvals[mi:mj])
            jc = np.asarray(jcols[ji:jj], dtype=PETSc.IntType)
            jv = np.asarray(jvals[ji:jj])
            select = ordinal[jc] >= 0
            ac = np.asarray(n + ordinal[jc[select]], dtype=PETSc.IntType)
            if len(mc) or len(ac):
                columns = np.r_[mc, ac].astype(PETSc.IntType)
                values = np.r_[mv, jv[select]]
                out.setValues([row], columns, values)
            if ordinal[row] >= 0 and len(jc):
                out.setValues(
                    [int(n+ordinal[row])], jc, jv
                )
        out.assemble()
    finally:
        out.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, True)
    return out


def _alg_norm(residual, is_alg):
    sub = residual.getSubVector(is_alg)
    try:
        return float(sub.norm())
    finally:
        residual.restoreSubVector(is_alg, sub)


def _set_full_original_model(system, z, *, t0):
    system.Scatter[0].scatter(z, system.GlobalVec)
    full = _check_real(
        system.GlobalVec.getArray(readonly=True),
        "GetFEM trial state",
    )
    system.gf_model.set_time(t0)
    system.gf_model.to_variables(full.copy())
    return full


def initialize_sparse_index_reduced_algebraic(system):
    """Initialize a DAE using distributed sparse PETSc projection + KKT.

    This opt-in implementation is independent of SCRIMP's old linear
    distributed LSQR backend and the serial dense experimental backend.
    Default dense method is retained until native MPI qualification.
    """
    atol, rtol, accuracy, max_passes, kr, ka = _options(system)
    n, dynamic, alg = _intervals(
        system, allow_nonlinear=True, allow_lumped=True,
        allow_substituted=True,
    )
    mpi = system.stiffness.getComm().tompi4py()
    if any(b.get_explicit() for b in system.bricks.values()):
        raise UnsupportedSparseAlgebraicDAE(
            "Explicit lagged bricks need a separately qualified "
            "accepted-state initializer"
        )
    initial = _check_real(
        system.gf_model.from_variables(), "prescribed DAE state"
    )
    if initial.shape != (n,):
        raise ValueError("Incompatible GetFEM initial coefficient count")
    d = np.sort(np.concatenate([
        np.arange(start, start+size, dtype=np.int64)
        for start, size in dynamic.values()
    ]))
    if len(d) + len(alg) != n:
        raise ValueError("Incomplete differential/algebraic partition")
    t0 = float(system.time_scheme["t_0"])
    current = system.tangent_stiffness
    lo, hi = map(int, current.getOwnershipRange())
    if system.tangent_mass.getOwnershipRange() != (lo, hi):
        raise ValueError("Mass/stiffness ownership differs")
    owned_alg = alg[(alg >= lo) & (alg < hi)].astype(PETSc.IntType)
    base_global = system.GlobalVec.copy()
    objects = []
    accepted = False
    report = {
        "strategy": "algebraic",
        "backend": "sparse_mpi_index_reduced",
        "status": "REJECTED",
        "dofs": n,
        "differential_dofs": len(d),
        "algebraic_dofs": len(alg),
        "mpi_ranks": int(mpi.size),
        "sparse": True,
        "differential_initial_exact": False,
        "pseudo_ts_executed": False,
        "high_index_qualified": False,
    }
    system.initialization_report = report

    def keep(obj):
        objects.append(obj)
        return obj

    try:
        z = keep(current.createVecRight())
        zd = keep(z.duplicate())
        residual = keep(z.duplicate())
        z.setValues(
            np.arange(lo, hi, dtype=PETSc.IntType), initial[lo:hi]
        )
        z.assemble()
        zd.set(0.)
        index_a = keep(PETSc.IS().createGeneral(
            owned_alg, comm=current.getComm()
        ))

        def residual_now(t):
            system.IFunction(None, float(t), z, zd, residual)
            return _check_real(
                residual.getArray(readonly=True),
                "native DAE residual",
            )

        def stiffness_now():
            if not system.linear_stiffness:
                system.assemble_nl_stiffness()
            return (
                system.stiffness if system.linear_stiffness
                else system.tangent_stiffness
            )

        native = residual_now(t0)
        norm0 = _alg_norm(residual, index_a)
        tolerance = float(atol + rtol*norm0)
        target = float(min(tolerance, accuracy))
        history = []

        # Correct only native algebraic unknowns, with original dynamic
        # coefficient vectors fixed exactly. LSQR tolerates Jaa rank
        # deficiency caused by free reaction multipliers.
        for iteration in range(1, max_passes+1):
            norm = _alg_norm(residual, index_a)
            if norm <= target:
                break
            tangent = stiffness_now()
            aa = keep(tangent.createSubMatrix(index_a, index_a))
            rhs = keep(aa.createVecLeft())
            delta = keep(aa.createVecRight())
            sub = residual.getSubVector(index_a)
            try:
                rhs.getArray()[:] = -sub.getArray(readonly=True)
            finally:
                residual.restoreSubVector(index_a, sub)
            rhs.assemble()
            ksp = keep(PETSc.KSP().create(comm=aa.getComm()))
            ksp.setOptionsPrefix("scrimp_dae_sparse_project_")
            ksp.setOperators(aa)
            ksp.setType(PETSc.KSP.Type.LSQR)
            ksp.getPC().setType(PETSc.PC.Type.NONE)
            ksp.setTolerances(
                rtol=kr, atol=ka,
                max_it=max(1000, 10*len(alg))
            )
            ksp.setFromOptions()
            delta.set(0.)
            ksp.solve(rhs, delta)
            if int(ksp.getConvergedReason()) <= 0:
                raise InconsistentDAEInitialData(
                    "Sparse algebraic projection LSQR failed: "
                    f"reason={ksp.getConvergedReason()}"
                )
            corrections = _check_real(
                delta.getArray(readonly=True), "LSQR correction"
            )
            if len(corrections) != len(owned_alg):
                raise ValueError("Distributed algebraic projection layout mismatch")
            _set_full_original_model(system, z, t0=t0)
            improved = False
            for exponent in range(9):
                damp = 2.**(-exponent)
                z.setValues(
                    owned_alg, damp*corrections,
                    addv=PETSc.InsertMode.ADD_VALUES,
                )
                z.assemble()
                _set_full_original_model(system, z, t0=t0)
                residual_now(t0)
                candidate_norm = _alg_norm(residual, index_a)
                if candidate_norm < norm or candidate_norm <= target:
                    improved = True
                    break
                # Undo the last rejected correction everywhere.
                z.setValues(
                    owned_alg, -damp*corrections,
                    addv=PETSc.InsertMode.ADD_VALUES,
                )
                z.assemble()
            history.append({
                "pass": iteration,
                "native_algebraic_residual_l2": candidate_norm,
                "ksp_reason": int(ksp.getConvergedReason()),
                "ksp_iterations": int(ksp.getIterationNumber()),
                "damping": damp,
            })
            if not improved:
                raise InconsistentDAEInitialData(
                    "Sparse algebraic projection stagnated"
                )
            # PETSc objects are no longer needed until the next pass.
            # Keep their destruction deterministic across all MPI ranks.
            for obj in (ksp, delta, rhs, aa):
                objects.pop()
                obj.destroy()
        final_alg = _alg_norm(residual, index_a)
        report.update({
            "native_initial_algebraic_residual_l2": norm0,
            "native_final_algebraic_residual_l2": final_alg,
            "native_final_residual_l2": final_alg,
            "feasibility_tolerance": tolerance,
            "accuracy_target": target,
            "accuracy_target_met": bool(final_alg <= target),
            "passes": history,
        })
        if final_alg > target:
            raise InconsistentDAEInitialData(
                "Sparse algebraic projection failed: "
                f"||Fa||={final_alg:.9g}, target={target:.9g}"
            )
        projected = _set_full_original_model(system, z, t0=t0)
        if not np.array_equal(projected[d], initial[d]):
            raise RuntimeError(
                "Sparse algebraic projection changed prescribed dynamics"
            )

        # At fixed z0, R(t,z)=F(t,z,0). Time-differentiate the actual
        # algebraic residual (including time-dependent controls).
        time_h = 1e-6*max(1., abs(t0))
        plus = residual_now(t0+time_h)
        minus = residual_now(t0-time_h)
        time_derivative_local = (plus-minus)/(2*time_h)
        base = residual_now(t0)

        tangent = stiffness_now()
        mass = system.tangent_mass if not system.linear_mass else system.mass
        if not system.linear_mass:
            # Reassemble the nonlinear mass after stiffness, using
            # the exact accepted trial state (not a previous Newton z).
            system.assemble_nl_mass()
            mass = system.tangent_mass

        # Exact semiexplicit-mass check on distributed native PETSc CSR.
        rp, ci, vals = mass.getValuesCSR()
        mask_alg = np.zeros(n, dtype=bool)
        mask_alg[alg] = True
        local_max = 0.
        for pos, row in enumerate(range(lo, hi)):
            cols = np.asarray(ci[rp[pos]:rp[pos+1]], dtype=np.int64)
            v = np.asarray(vals[rp[pos]:rp[pos+1]])
            if mask_alg[row] or len(cols):
                chosen = v if mask_alg[row] else v[mask_alg[cols]]
                if len(chosen):
                    local_max = max(
                        local_max, float(np.max(np.abs(chosen)))
                    )
        mass_max = float(mpi.allreduce(local_max, op=MPI.MAX))
        report["max_abs_algebraic_mass_entry"] = mass_max
        if mass_max > 1e-11:
            raise UnsupportedSparseAlgebraicDAE(
                "Nonzero algebraic mass row/column: "
                f"{mass_max:.9g}"
            )

        aug = keep(_build_augmented_csr(mass, tangent, alg))
        augmented_rhs = keep(aug.createVecLeft())
        augmented_solution = keep(aug.createVecRight())
        ordinal = np.full(n, -1, dtype=np.int64)
        ordinal[alg] = np.arange(len(alg), dtype=np.int64)
        for loc, row in enumerate(range(lo, hi)):
            augmented_rhs.setValue(row, -base[loc])
            if ordinal[row] >= 0:
                augmented_rhs.setValue(
                    n+int(ordinal[row]),
                    -time_derivative_local[loc],
                )
        augmented_rhs.assemble()
        augmented_solution.set(0.)
        solver = keep(PETSc.KSP().create(comm=aug.getComm()))
        solver.setOptionsPrefix("scrimp_dae_sparse_index_")
        solver.setOperators(aug)
        # Compare minimal-residual GMRES against the validated LSQR
        # baseline without introducing a normal-equations matrix.
        solver_type = os.environ.get(
            "SCRIMP_DAE_SPARSE_KSP", "gmres"
        ).strip().lower()
        if solver_type not in ("lsqr", "gmres"):
            raise ValueError("SCRIMP_DAE_SPARSE_KSP must be lsqr or gmres")
        solver.setType(
            PETSc.KSP.Type.GMRES if solver_type == "gmres"
            else PETSc.KSP.Type.LSQR
        )
        if solver_type == "gmres":
            solver.setGMRESRestart(min(n+len(alg), 200))
        solver.getPC().setType(PETSc.PC.Type.NONE)
        solver.setTolerances(
            rtol=kr, atol=ka,
            max_it=max(3000, 20*(n+len(alg)))
        )
        solver.setFromOptions()
        # LSQR may report normal-equations convergence while the
        # TRUE KKT residual is still too large. Defect correction must
        # use the original sparse operator, never normal-equation
        # estimates or an artificially relaxed acceptance threshold.
        # #43 experimental serial reference. The generic distributed
        # PETSc/SLEPc nullspace backend is NOT qualified yet. Never select
        # the dense-SVD reference implicitly or on more than one rank.
        reference_mode = os.environ.get(
            "SCRIMP_DAE_RANK_REDUCED_REFERENCE", "0"
        ).strip()
        if reference_mode not in ("0", "1"):
            raise ValueError(
                "SCRIMP_DAE_RANK_REDUCED_REFERENCE must be 0 or 1"
            )
        distributed_mode = os.environ.get(
            "SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED", "0"
        ).strip()
        if distributed_mode not in ("0", "1"):
            raise ValueError(
                "SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED must be 0 or 1"
            )
        if reference_mode == "1" and distributed_mode == "1":
            raise ValueError(
                "Choose exactly one #43 experimental rank-reduced backend"
            )
        if distributed_mode == "1":
            from scrimp.utils.rank_reduced_distributed import (
                solve_native_distributed_reduced,
            )
            # The returned vector holds native [zdot, reaction] entries,
            # distributed by the original augmented *row* ownership.
            # Its first n entries are in ORIGINAL model order. The
            # destination may have a different column partition; PETSc
            # handles any off-rank values at VecAssembly.
            reduced = solve_native_distributed_reduced(
                PETSc, mass, tangent, alg, augmented_rhs
            )
            try:
                xlo, xhi = reduced.vector.getOwnershipRange()
                augmented_solution.set(0.)
                if xhi > xlo:
                    augmented_solution.setValues(
                        np.arange(xlo, xhi, dtype=PETSc.IntType),
                        reduced.vector.getArray(readonly=True),
                    )
                augmented_solution.assemble()
                reason = int(reduced.report["native_mumps_ksp_reason"])
                iterations = int(reduced.report["native_mumps_ksp_iterations"])
                report["rank_reduced_distributed"] = reduced.report
            finally:
                reduced.vector.destroy()
            solver_type = "rank_reduced_distributed_slepc_mumps_experimental"
        elif reference_mode == "1":
            from scrimp.utils.rank_reduced_reference import (
                solve_native_serial_reference,
            )
            reduced = solve_native_serial_reference(
                PETSc, mass, tangent, alg, augmented_rhs
            )
            # Historical bounded serial reference stays UNCHANGED.
            augmented_solution.setValues(
                np.arange(n + len(alg), dtype=PETSc.IntType),
                reduced.vector,
            )
            augmented_solution.assemble()
            reason = int(reduced.report["native_mumps_ksp_reason"])
            iterations = int(reduced.report["native_mumps_ksp_iterations"])
            report["rank_reduced_reference"] = reduced.report
            solver_type = "rank_reduced_serial_mumps_reference"
        else:
            solver.solve(augmented_rhs, augmented_solution)
            reason = int(solver.getConvergedReason())
            iterations = int(solver.getIterationNumber())
        augmented_error_vec = keep(aug.createVecLeft())
        correction = keep(aug.createVecRight())
        rhs_norm = float(augmented_rhs.norm())
        history_kkt = []
        for refinement in range(5):
            aug.mult(augmented_solution, augmented_error_vec)
            augmented_error_vec.axpy(-1., augmented_rhs)
            augmented_error = float(augmented_error_vec.norm())
            if ((reference_mode == "1" or distributed_mode == "1") and augmented_error >
                    1e-10*max(1., rhs_norm)):
                # Do NOT refine a reduced-KKT result by subsequently
                # solving the structurally singular *unreduced* KKT.
                raise InconsistentDAEInitialData(
                    "Native reduced KKT failed original sparse matrix "
                    f"verification: ||Kx-b||={augmented_error:.9g}"
                )
            history_kkt.append(augmented_error)
            print(
                f"SPARSE DAE augmented KKT residual refinement={refinement}: "
                f"{augmented_error:.12e}, KSP reason={reason}, "
                f"iterations={iterations}",
                flush=True,
            )
            if reason <= 0 or augmented_error <= 1e-10*max(1.,rhs_norm):
                break
            # The next LSQR run solves K*correction=b-K*x.
            # All refinement vectors are PETSc distributed.
            augmented_error_vec.scale(-1.)
            correction.set(0.)
            solver.solve(augmented_error_vec, correction)
            reason = int(solver.getConvergedReason())
            iterations += int(solver.getIterationNumber())
            augmented_solution.axpy(1., correction)
        # Re-evaluate the residual after the final correction, since a
        # stopped loop may still hold a negated correction RHS vector.
        aug.mult(augmented_solution, augmented_error_vec)
        augmented_error_vec.axpy(-1., augmented_rhs)
        augmented_error = float(augmented_error_vec.norm())
        report.update({
            "sparse_augmented_dofs": n+len(alg),
            "sparse_augmented_nnz": int(aug.getInfo()["nz_used"]),
            "sparse_ksp_type": solver_type,
            "sparse_ksp_reason": reason,
            "sparse_ksp_iterations": iterations,
            "sparse_ksp_residual_history": history_kkt,
            "sparse_ksp_residual_l2": augmented_error,
        })
        if reason <= 0 or augmented_error > 1e-10*max(1., rhs_norm):
            raise InconsistentDAEInitialData(
                "Sparse differentiated KKT unresolved after native "
                f"residual refinement: reason={reason}, "
                f"||Kx-b||={augmented_error:.9g}"
            )

        # First n KKT coefficients encode native zdot. The following
        # na coefficients are algebraic REACTION corrections. Each
        # MPI process inserts only its own augmented-vector entries,
        # without gathering either matrix or solution.
        xlo, xhi = map(int, augmented_solution.getOwnershipRange())
        values = _check_real(
            augmented_solution.getArray(readonly=True),
            "augmented solution",
        )
        rate_rows = np.arange(xlo, min(xhi,n),dtype=PETSc.IntType)
        zd.set(0.)
        if len(rate_rows):
            zd.setValues(
                rate_rows, values[:len(rate_rows)],
            )
        zd.assemble()
        react_rows = np.arange(max(xlo,n),xhi,dtype=np.int64)
        if len(react_rows):
            corresponding = alg[react_rows-n]
            z.setValues(
                corresponding.astype(PETSc.IntType),
                values[(react_rows-xlo)],
                addv=PETSc.InsertMode.ADD_VALUES,
            )
        z.assemble()

        updated = _set_full_original_model(system, z, t0=t0)
        if not np.array_equal(updated[d], initial[d]):
            raise RuntimeError(
                "KKT reaction correction modified differential data"
            )
        native_final = residual_now(t0)
        full_error = float(residual.norm())
        algebraic_final = _alg_norm(residual, index_a)
        if not system.linear_stiffness:
            system.assemble_nl_stiffness()
        tangent = stiffness_now() if system.linear_stiffness else system.tangent_stiffness
        jt = keep(tangent.createVecLeft())
        tangent.mult(zd, jt)
        # Re-evaluate the *actual* ∂tR_a at the accepted algebraic state.
        plus_final = residual_now(t0+time_h)
        minus_final = residual_now(t0-time_h)
        new_time_derivative_local = (plus_final-minus_final)/(2*time_h)
        derivative = jt.getArray()
        for loc, row in enumerate(range(lo, hi)):
            if ordinal[row] >= 0:
                derivative[loc] += new_time_derivative_local[loc]
            else:
                derivative[loc] = 0.
        jt.assemble()
        tangency = _alg_norm(jt, index_a)
        residual_now(t0)
        report.update({
            "native_full_initial_residual_l2": full_error,
            "native_final_algebraic_residual_l2": algebraic_final,
            "native_final_residual_l2": algebraic_final,
            "differentiated_constraint_residual_l2": tangency,
            "hidden_constraint_count": (
                report["rank_reduced_distributed"]["nullity_jaa"]
                if distributed_mode == "1" else (
                    report["rank_reduced_reference"]["nullity_jaa"]
                    if reference_mode == "1" else None
                )
            ),
        })
        if (full_error > max(1e-9,10*target)
                or tangency > max(1e-8,20*target)
                or algebraic_final > target):
            raise InconsistentDAEInitialData(
                "Sparse initializer rejected by original DAE: "
                f"||F||={full_error:.9g}, ||F_a||={algebraic_final:.9g}, "
                f"||dot F_a||={tangency:.9g}"
            )
        # These arrays are only a diagnostic; PETSc has already solved
        # the distributed system without a gathered dense matrix.
        system.Scatter[0].scatter(zd, system.GlobalVec)
        rates = _check_real(
            system.GlobalVec.getArray(readonly=True),
            "accepted initial rates",
        )
        report.update({
            "status": "PASS",
            "differential_initial_exact": True,
            "initial_dynamic_rate": rates[d].tolist(),
            "initial_algebraic_rate": rates[alg].tolist(),
            "qualified_one_differentiation": True,
        })
        _set_full_original_model(system,z,t0=t0)
        accepted = True
        return report
    except Exception as exc:
        report["status"] = "REJECTED"
        report["rejection_reason"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        if not accepted:
            base_global.copy(system.GlobalVec)
            system.gf_model.set_time(t0)
            system.gf_model.to_variables(initial.copy())
        system.disable_all_bricks()
        for obj in reversed(objects):
            obj.destroy()
        base_global.destroy()
