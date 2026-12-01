# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Index-reduced algebraic DAE initialization, independent of the model.

For F(t,z,zd)=M(z)*zd+R(t,z)=0 with z=(x,a) and fixed prescribed
differential x0:

1. Solve F_a(t0,x0,a,0)=0 by rank-revealing Newton projection.
2. Form J_aa=∂F_a/∂a. For rank deficiency k, the LEFT nullspace of
   J_aa defines k hidden differentiated constraints on xdot.
3. The RIGHT nullspace of J_aa contains the free algebraic reaction
   coefficients. Find the xdot and reaction corrections together:
       [M_dd, J_da V] [xdot] = [-F_d]
       [W^T J_ad, 0] [eta ]   [-W^T ∂_t F_a]
   where W,V span the left/right nullspaces of J_aa.
4. Verify the ORIGINAL GetFEM/PETSc IFunction on the complete initial
   (z,zd), verify tangent differentiated constraints, and preserve x0.

No special PDE, wall, FE shape, user variable name, or pseudo-time step.
This first dense rank-revealing backend is intentionally serial and
size-limited; larger/MPI nonlinear DAEs are explicitly rejected rather
than implicitly approximated or silently falling back to pseudo-TS.
The original distributed linear 'algebraic' backend is unchanged.

This solves regular index-one and qualified index-two cases. More
general higher-index DAEs and singular differential masses must be
handled explicitly, not misclassified as consistent.
"""

import numpy as np
from petsc4py import PETSc

from scrimp.utils.dae_initialization import (
    _intervals, _options, InconsistentDAEInitialData,
)


class UnsupportedIndexReducedDAE(ValueError):
    """Automatic rank-one index reduction cannot certify this DAE."""


def _real_dense(mat, *, maximum_dofs=512):
    """Inspect an assembled *serial* PETSc matrix without FE assumptions."""
    n, m = map(int, mat.getSize())
    if n != m or n > maximum_dofs:
        raise UnsupportedIndexReducedDAE(
            f"Index-reduced algebraic backend needs square matrix "
            f"with at most {maximum_dofs} DOFs (received {n}x{m})"
        )
    if int(mat.getComm().getSize()) != 1:
        raise UnsupportedIndexReducedDAE(
            "Index-reduced algebraic backend currently requires MPI=1"
        )
    ptr, columns, vals = mat.getValuesCSR()
    if len(ptr) != n + 1:
        raise UnsupportedIndexReducedDAE("Unexpected PETSc CSR ownership")
    result = np.zeros((n, n), dtype=float)
    values = np.asarray(vals)
    if np.iscomplexobj(values):
        if np.max(np.abs(values.imag), initial=0.) > 1e-12:
            raise UnsupportedIndexReducedDAE(
                "Real DAE has significant imaginary matrix coefficients"
            )
        values = values.real
    for i in range(n):
        result[i, columns[ptr[i]:ptr[i+1]]] = values[ptr[i]:ptr[i+1]]
    if not np.all(np.isfinite(result)):
        raise UnsupportedIndexReducedDAE("Nonfinite DAE tangent")
    return result


def _nullspaces(jacobian, *, relative_cutoff=1e-10):
    """Return rank, left and right nullspaces from one SVD."""
    u, singular, vt = np.linalg.svd(jacobian, full_matrices=True)
    threshold = max(
        1e-13, relative_cutoff*float(singular[0]) if len(singular) else 0.
    )
    rank = int(np.count_nonzero(singular > threshold))
    return rank, u[:, rank:], vt[rank:, :].T, threshold


def _rank_reduced_step(mass_dd, fd, jac_ad, jac_da,
                       left_null, right_null, time_algebraic):
    """Model-independent hidden-constraint and reaction KKT solve."""
    nd = len(fd)
    rank_loss = left_null.shape[1]
    if right_null.shape[1] != rank_loss:
        raise UnsupportedIndexReducedDAE("Left/right nullity mismatch")
    if mass_dd.shape != (nd, nd):
        raise UnsupportedIndexReducedDAE("Invalid differential mass block")
    if rank_loss:
        kkt = np.block([
            [mass_dd, jac_da @ right_null],
            [left_null.T @ jac_ad,
             np.zeros((rank_loss, rank_loss))],
        ])
        rhs = np.r_[-fd, -left_null.T @ time_algebraic]
    else:
        kkt = mass_dd
        rhs = -fd
    singular = np.linalg.svd(kkt, compute_uv=False)
    if (not len(singular) or singular[-1] <=
            max(1e-13, 1e-12*singular[0])):
        raise UnsupportedIndexReducedDAE(
            "Differentiated-constraint KKT is singular/ill-conditioned"
        )
    solution = np.linalg.solve(kkt, rhs)
    error = float(np.linalg.norm(kkt@solution-rhs))
    if error > 1e-9*max(1., np.linalg.norm(rhs)):
        raise InconsistentDAEInitialData(
            f"Index-reduced DAE acceleration residual {error:.9g}"
        )
    return solution[:nd], solution[nd:], error


def initialize_index_reduced_algebraic(system):
    """Project algebraic unknowns, determine reactions, preserve states.

    Native matrix/residual acceptance is mandatory. The caller must be
    between GetFEM/PETSc allocation and physical TS creation.
    """
    atol, rtol, accuracy, max_passes, _, _ = _options(system)
    limit = int(system.time_scheme.getString("init_algebraic_dense_max_dofs", "512"))
    if limit < 1 or limit > 4096:
        raise ValueError("init_algebraic_dense_max_dofs must be in [1,4096]")
    n, dynamic, a = _intervals(
        system, allow_nonlinear=True, allow_lumped=True,
        allow_substituted=True,
    )
    if system.stiffness.getComm().getSize() != 1 or n > limit:
        raise UnsupportedIndexReducedDAE(
            f"General nonlinear 'algebraic' currently supports MPI=1, "
            f"at most {limit} DOFs (received {n}); legacy linear MPI "
            f"initialization remains available"
        )
    raw = np.asarray(system.gf_model.from_variables())
    if (np.iscomplexobj(raw) and
            np.max(np.abs(raw.imag), initial=0.) > 1e-12):
        raise UnsupportedIndexReducedDAE("Only real DAE initial states supported")
    original = np.asarray(raw.real, dtype=float).copy()
    if original.shape != (n,) or not np.all(np.isfinite(original)):
        raise ValueError("Nonfinite initial GetFEM variables")
    d = np.sort(np.concatenate([
        np.arange(i, i+w, dtype=int) for i, w in dynamic.values()
    ]))
    t0 = float(system.time_scheme["t_0"])
    backup_global = system.GlobalVec.copy()
    objects = []
    accepted = False
    report = {
        "strategy": "algebraic", "backend": "rank_reduced_dense",
        "status": "REJECTED",
        "dofs": n, "differential_dofs": len(d),
        "algebraic_dofs": len(a), "differential_initial_exact": False,
        "pseudo_ts_executed": False, "high_index_qualified": False,
    }
    system.initialization_report = report

    def keep(obj):
        objects.append(obj)
        return obj

    try:
        z = keep(system.tangent_stiffness.createVecRight())
        zd = keep(z.duplicate())
        residual = keep(z.duplicate())
        z.setValues(np.arange(n, dtype=PETSc.IntType), original)
        z.assemble()
        zd.set(0.)

        def current_residual(time):
            system.IFunction(None, time, z, zd, residual)
            result = np.asarray(residual.getArray(readonly=True))
            if np.iscomplexobj(result):
                if np.max(np.abs(result.imag), initial=0.) > 1e-10:
                    raise UnsupportedIndexReducedDAE(
                        "Complex initial IFunction residual"
                    )
                result = result.real
            return np.asarray(result, dtype=float).copy()

        def current_jacobian():
            if not system.linear_stiffness:
                system.assemble_nl_stiffness()
            source = (system.stiffness if system.linear_stiffness
                      else system.tangent_stiffness)
            return _real_dense(source, maximum_dofs=limit)

        r = current_residual(t0)
        initial_norm = float(np.linalg.norm(r[a]))
        tolerance = atol + rtol*initial_norm
        target = min(tolerance, accuracy)
        history = []
        for iteration in range(1, max_passes+1):
            if np.linalg.norm(r[a]) <= target:
                break
            j = current_jacobian()
            j_aa = j[np.ix_(a,a)]
            rank, _, _, cutoff = _nullspaces(j_aa)
            correction = np.linalg.lstsq(
                j_aa, -r[a], rcond=cutoff/max(
                    np.linalg.norm(j_aa, ord=2), 1e-30
                )
            )[0]
            updated = np.asarray(z.getArray(readonly=True).real).copy()
            updated[a] += correction
            if not np.array_equal(updated[d], original[d]):
                raise RuntimeError("Algebraic projection altered differential states")
            z.setValues(np.arange(n, dtype=PETSc.IntType), updated)
            z.assemble()
            r = current_residual(t0)
            history.append({
                "pass": iteration,
                "algebraic_rank": rank,
                "native_algebraic_residual_l2": float(np.linalg.norm(r[a])),
                "algebraic_correction_l2": float(np.linalg.norm(correction)),
            })
        final_alg = float(np.linalg.norm(r[a]))
        report.update({
            "native_initial_algebraic_residual_l2": initial_norm,
            "native_final_algebraic_residual_l2": final_alg,
            "native_final_residual_l2": final_alg,
            "accuracy_target_met": bool(final_alg <= target),
            "feasibility_tolerance": tolerance,
            "accuracy_target": target,
            "passes": history,
        })
        if final_alg > target:
            raise InconsistentDAEInitialData(
                "Fixed differential initial data have no consistent "
                f"algebraic projection: ||Fa||={final_alg:.9g}, "
                f"target={target:.9g}"
            )

        j = current_jacobian()
        mass = _real_dense(system.tangent_mass, maximum_dofs=limit)
        # A true semi-explicit DAE has no algebraic derivative columns
        # and no mass on algebraic rows. Reject ambiguous classifications.
        if (np.max(np.abs(mass[a,:]), initial=0.) > 1e-11
                or np.max(np.abs(mass[:,a]), initial=0.) > 1e-11):
            raise UnsupportedIndexReducedDAE(
                "Mass operator couples algebraic rates/rows"
            )
        j_aa = j[np.ix_(a,a)]
        rank, left_null, right_null, cutoff = _nullspaces(j_aa)
        rank_loss = len(a) - rank

        # Partial time derivative of the native algebraic residual at a
        # *fixed* initial coefficient vector. No user-defined force law.
        time_derivative = np.zeros(len(a))
        if rank_loss:
            h = 1e-6*max(1., abs(t0))
            forward = current_residual(t0+h)[a]
            backward = current_residual(t0-h)[a]
            time_derivative = (forward-backward)/(2*h)
            r = current_residual(t0)
        fd = r[d]
        xdot, eta, kkt_error = _rank_reduced_step(
            mass[np.ix_(d,d)], fd,
            j[np.ix_(a,d)], j[np.ix_(d,a)],
            left_null, right_null, time_derivative,
        )
        start = np.asarray(z.getArray(readonly=True).real).copy()
        start[a] += right_null @ eta
        z.setValues(np.arange(n,dtype=PETSc.IntType),start)
        z.assemble()
        r = current_residual(t0)
        final_alg = float(np.linalg.norm(r[a]))
        if final_alg > target:
            raise InconsistentDAEInitialData(
                "Algebraic reaction correction invalidated constraints"
            )

        # Recover an algebraic rate satisfying the differentiated
        # constraints (it does NOT enter the original mass operator).
        algebraic_rates = np.linalg.lstsq(
            j_aa, -j[np.ix_(a,d)]@xdot-time_derivative,
            rcond=cutoff/max(np.linalg.norm(j_aa,ord=2),1e-30),
        )[0]
        tangent_error = float(np.linalg.norm(
            j[np.ix_(a,d)]@xdot+j_aa@algebraic_rates+time_derivative
        ))
        rates = np.zeros(n)
        rates[d] = xdot
        rates[a] = algebraic_rates
        zd.setValues(np.arange(n,dtype=PETSc.IntType),rates)
        zd.assemble()
        r = current_residual(t0)
        full_residual = float(np.linalg.norm(r))
        report.update({
            "native_full_initial_residual_l2": full_residual,
            "native_final_algebraic_residual_l2": final_alg,
            "algebraic_jacobian_rank": rank,
            "hidden_constraint_count": rank_loss,
            "differentiated_constraint_residual_l2": tangent_error,
            "initial_dynamic_rate": rates[d].tolist(),
            "initial_algebraic_rate": rates[a].tolist(),
            "kkt_residual_l2": kkt_error,
        })
        if (full_residual > max(1e-9, 10*target)
                or tangent_error > 1e-8):
            raise InconsistentDAEInitialData(
                "Initial state/derivatives fail production DAE or "
                f"differentiated constraints: ||F||={full_residual:.9g}, "
                f"||dFa/dt||={tangent_error:.9g}"
            )
        state_final = np.asarray(z.getArray(readonly=True).real).copy()
        if not np.array_equal(state_final[d], original[d]):
            raise RuntimeError("Algebraic DAE modified prescribed states")
        system.gf_model.set_time(t0)
        system.gf_model.to_variables(state_final)
        report.update({
            "status": "PASS",
            "differential_initial_exact": True,
            "high_index_qualified": bool(rank_loss),
        })
        accepted = True
        return report
    except Exception as exc:
        report["status"] = "REJECTED"
        report["reason"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        if not accepted:
            backup_global.copy(system.GlobalVec)
            system.gf_model.set_time(t0)
            system.gf_model.to_variables(original.copy())
        system.disable_all_bricks()
        for obj in reversed(objects):
            obj.destroy()
        backup_global.destroy()
