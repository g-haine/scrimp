# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Diagnostic-only singularity audit of the REAL assembled DAE KKT.

This test deliberately uses dense SVD ONLY to study small, accepted
test systems. It is not imported by the production sparse/MPI backend.

In a semiexplicit DAE, if w is a right nullvector of J_aa, then
g=(0_d,w,0_reactions) is an exact right nullvector of

              K = [M  J[:,a]]
                  [J[a,:]  0].

The "free" algebraic rate w does NOT necessarily represent a
nonuniqueness of the physical rates or wall reactions. We verify this
algebraic statement against actual GetFEM/PETSc matrices.
"""

import argparse
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "sandbox"))

from scrimp.utils.dae_initialization import _intervals
from scrimp.utils.sparse_index_reduced_dae import _build_augmented_csr
from sloshing_tank import sloshing_tank


def dense_serial(matrix):
    """Expand a serial PETSc AIJ only for a bounded diagnostic SVD."""
    rows, cols = map(int, matrix.getSize())
    if max(rows, cols) > 1024:
        raise ValueError("Dense analysis is test-only and capped at 1024")
    if matrix.getComm().getSize() != 1:
        raise ValueError("This diagnostic intentionally requires MPI=1")
    indptr, indices, values = matrix.getValuesCSR()
    if len(indptr) != rows + 1:
        raise ValueError("Unexpected PETSc CSR structure")
    out = np.zeros((rows, cols), dtype=float)
    values = np.asarray(values)
    if np.iscomplexobj(values):
        if np.max(np.abs(values.imag), initial=0.) > 1e-12:
            raise ValueError("Unexpected complex matrix values")
        values = values.real
    for i in range(rows):
        out[i, np.asarray(indices[indptr[i]:indptr[i+1]], dtype=int)] = (
            values[indptr[i]:indptr[i+1]]
        )
    return out


def rank_info(a):
    singular = np.linalg.svd(a, compute_uv=False)
    threshold = max(1e-12, 1e-10 * float(singular[0]))
    rank = int(np.sum(singular > threshold))
    nullity = int(a.shape[1] - rank)
    positive = singular[:rank]
    cond_nonzero = float(
        positive[0] / positive[-1] if len(positive) else np.inf
    )
    return singular, rank, nullity, threshold, cond_nonzero


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mesh-size", type=float, default=0.25)
    args = parser.parse_args()
    tank = sloshing_tank(
        walls="closed",
        initialization="algebraic",
        mesh_size=args.mesh_size,
        time_step=.01, save_step=.01, final_time=.02,
        time_scheme="cn",
    )
    report = tank.initialization_report
    if report["status"] != "PASS":
        raise AssertionError(report)
    if report["backend"] != "rank_reduced_dense":
        raise AssertionError("This serial audit uses the accepted dense oracle")

    # The TSSolve() postprocessing re-enables all GetFEM bricks.
    # Restore EXACTLY the accepted t=0 state and rebuild only the
    # stiffness/mass bricks used by the initializer at that state.
    state0 = np.asarray(tank.solution["z"][0]).real.copy()
    model = tank.gf_model
    model.set_time(float(tank.solution["t"][0]))
    model.to_variables(state0)
    tank.disable_all_bricks()
    tank.assemble_nl_stiffness()
    tank.assemble_nl_mass()
    n, dynamic, alg = _intervals(
        tank, allow_nonlinear=True, allow_lumped=True,
        allow_substituted=True,
    )
    all_rows = np.arange(n, dtype=int)
    dyn = np.setdiff1d(all_rows, alg)
    m = dense_serial(tank.tangent_mass)
    j = dense_serial(tank.tangent_stiffness)
    sparse_aug = _build_augmented_csr(
        tank.tangent_mass, tank.tangent_stiffness, alg,
    )
    try:
        K = dense_serial(sparse_aug)
    finally:
        sparse_aug.destroy()
    if not np.allclose(
        K,
        np.block([
            [m, j[:, alg]],
            [j[alg, :], np.zeros((len(alg), len(alg)))],
        ]),
        atol=1e-13, rtol=0.,
    ):
        raise AssertionError("PETSc K differs from block formula")

    mass_algebraic = max(
        np.max(np.abs(m[:, alg]), initial=0.),
        np.max(np.abs(m[alg, :]), initial=0.),
    )
    if mass_algebraic > 1e-10:
        raise AssertionError(f"Non-semiexplicit mass: {mass_algebraic}")

    jaa = j[np.ix_(alg, alg)]
    _, _, vt = np.linalg.svd(jaa, full_matrices=True)
    s_aa, rank_a, null_a, cutoff_a, cond_aa = rank_info(jaa)
    s_K, rank_k, null_K, cutoff_k, cond_K = rank_info(K)
    print(
        f"KKT STRUCTURE h={args.mesh_size} N={n} "
        f"differential={len(dyn)} algebraic={len(alg)} "
        f"augmented={len(K)}",
        flush=True,
    )
    print(
        f"J_aa: rank={rank_a}, nullity={null_a}, "
        f"positive-spectrum-condition={cond_aa:.6e}, "
        f"smallest=[{', '.join(f'{v:.4e}' for v in s_aa[-6:])}]",
        flush=True,
    )
    print(
        f"K: rank={rank_k}, nullity={null_K}, "
        f"positive-spectrum-condition={cond_K:.6e}, "
        f"smallest=[{', '.join(f'{v:.4e}' for v in s_K[-6:])}]",
        flush=True,
    )

    # Probe the exact gauge directions supported on the algebraic
    # time derivative, without disturbing any physical state rate.
    gauge = vt[rank_a:, :]
    maximum = 0.
    # Variable labels are diagnostics only; never used in the solver.
    for pos, basis in enumerate(gauge):
        seen_variables = set()
        g = np.zeros(n + len(alg))
        g[alg] = basis
        relative = np.linalg.norm(K @ g) / max(
            np.linalg.norm(K, ord=2) * np.linalg.norm(g), 1e-30
        )
        maximum = max(maximum, relative)
        print(
            f"GAUGE algebraic-rate direction {pos}: "
            f"||K*g||/(||K||*||g||)={relative:.9e}",
            flush=True,
        )
        if relative > 1e-10:
            raise AssertionError(
                "Predicted free algebraic rate is not a KKT nullvector"
            )
        # Interpret the generic algebraic index partition in terms
        # of model variable names. There is NO model-name dependency
        # in the production initializer.
        contributions = []
        for port in tank.ports.values():
            names = (
                [port.get_flow(), port.get_effort()]
                if port.get_algebraic() and not port.get_substituted()
                else ([port.get_flow()] if port.get_algebraic()
                      else ([] if port.get_substituted()
                            else [port.get_effort()]))
            )
            for name in names:
                if not name or name in seen_variables:
                    continue
                seen_variables.add(name)
                try:
                    first, count = model.interval_of_variable(name)
                except (KeyError, ValueError, RuntimeError):
                    continue
                idx = np.nonzero(
                    (alg >= first) & (alg < first + count)
                )[0]
                weight = float(np.linalg.norm(basis[idx]))
                contributions.append((name, weight))
        biggest = sorted(contributions, key=lambda x: -x[1])[:6]
        print("  Dominant algebraic-rate components:", biggest, flush=True)

    if null_a < 1:
        raise AssertionError(
            "Expected hidden constraints in this closed-wall pilot"
        )
    if null_K < null_a:
        raise AssertionError(
            "Full KKT fails to contain J_aa's algebraic-rate gauge"
        )
    if null_a != report["hidden_constraint_count"]:
        raise AssertionError(
            f"Native Jaa nullity {null_a} vs dense oracle "
            f"{report['hidden_constraint_count']}"
        )
    print(
        f"PASS_DAE_NATIVE_KKT_GAUGE_ANALYSIS "
        f"h={args.mesh_size} null_aa={null_a} null_K={null_K} "
        f"gauge_error={maximum:.3e}",
        flush=True,
    )


if __name__ == "__main__":
    main()
