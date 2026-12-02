# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Short native qualification of generic 'algebraic' on OTHER DAEs.

Use the actual canonical finite-dimensional examples with one isolated
testing hook: start from wrong algebraic co-energy values, enable the
generic initializer, and leave all physical bricks, states, integrators
and solver settings unchanged.

No helper from the sloshing example is imported.
"""

import argparse
import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
from mpi4py import MPI

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "examples"))
import scrimp as S  # source of the checked-out research branch, not image wheel

from mass_spring_damper import mass_spring_damper
from nonlinear_pendulum import nonlinear_pendulum


def check_native(model, sys_dae, dynamic0, expected_efforts, expected_backend):
    mpi = MPI.COMM_WORLD
    report = sys_dae.initialization_report
    if report is None:
        raise AssertionError("Canonical example skipped the algebraic initializer")
    assert report["status"] == "PASS", report
    assert report["strategy"] == "algebraic", report
    assert report["backend"] == expected_backend, report
    assert report["differential_initial_exact"], report
    assert not report["pseudo_ts_executed"], report
    assert float(report["native_full_initial_residual_l2"]) < 1e-8, report
    assert float(report["differentiated_constraint_residual_l2"]) < 1e-8, report
    assert sys_dae.last_ts_converged_reason > 0

    for name, value in dynamic0.items():
        actual = np.asarray(sys_dae.get_solution(name)[0]).real.ravel()
        assert actual.size == 1, (name, actual)
        assert np.array_equal(actual, np.array([value])), (name, actual, value)
    for name, value in expected_efforts.items():
        actual = np.asarray(sys_dae.get_solution(name)[0]).real.ravel()
        assert np.allclose(actual, value, atol=1e-10, rtol=0), (
            name, actual, value
        )
    fields = ("q", "p") if model == "mass_spring" else ("theta", "p")
    for name in fields:
        values = np.asarray(sys_dae.get_solution(name), dtype=float).ravel()
        assert len(values) >= 3, (model, name, values)
        assert np.all(np.isfinite(values)), (model, name)

    result = {
        "status": "PASS",
        "model": model,
        "backend": report["backend"],
        "ranks": mpi.size,
        "dae_residual_l2": float(report["native_full_initial_residual_l2"]),
        "differentiated_constraint_residual_l2": float(
            report["differentiated_constraint_residual_l2"]
        ),
        "hidden_constraints": report["hidden_constraint_count"],
        "differential_data_exact": True,
    }
    if mpi.rank == 0:
        print("PASS_DAE_OTHER_MODEL " + json.dumps(result, sort_keys=True),
              flush=True)


def run(model, backend):
    # The canonical examples intentionally supply precomputed exact
    # co-energies and set init_step=False. A dedicated wrapper makes
    # the test challenge the production algebraic projector instead.
    original = S.DPHS.set_time_scheme
    applied = []

    def enable_algebraic(system, **options):
        if options.get("init_step") is False:
            if model == "mass_spring":
                system.gf_model.set_variable("e_q", np.array([0.]))
                system.gf_model.set_variable("e_p", np.array([0.]))
            else:
                system.gf_model.set_variable("e_theta", np.array([0.]))
                system.gf_model.set_variable("e_p", np.array([0.]))
            options = dict(options, init_step=True,
                           init_step_ts_type="algebraic")
            applied.append(True)
        return original(system, **options)

    original_backend = os.environ.get("SCRIMP_DAE_ALGEBRAIC_BACKEND")
    os.environ["SCRIMP_DAE_ALGEBRAIC_BACKEND"] = backend
    try:
        with patch.object(S.DPHS, "set_time_scheme", enable_algebraic):
            if model == "mass_spring":
                model_obj = mass_spring_damper(
                    final_time=.02, time_step=.01, plot=False
                )
            else:
                model_obj = nonlinear_pendulum(
                    final_time=.02, time_step=.01,
                    initial_angle=1.2, torque_amplitude=0., plot=False
                )
        assert applied == [True], applied
    finally:
        if original_backend is None:
            os.environ.pop("SCRIMP_DAE_ALGEBRAIC_BACKEND", None)
        else:
            os.environ["SCRIMP_DAE_ALGEBRAIC_BACKEND"] = original_backend

    if model == "mass_spring":
        check_native(
            model, model_obj, {"q": .4, "p": 0.},
            {"e_q": 2., "e_p": 0.},
            "rank_reduced_dense" if backend == "dense"
            else "sparse_mpi_index_reduced",
        )
    else:
        check_native(
            model, model_obj, {"theta": 1.2, "p": 0.},
            {"e_theta": 9.81*np.sin(1.2), "e_p": 0.},
            "rank_reduced_dense" if backend == "dense"
            else "sparse_mpi_index_reduced",
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model",
                        choices=("mass_spring", "pendulum"),
                        required=True)
    parser.add_argument("--backend",
                        choices=("dense", "sparse"), required=True)
    args = parser.parse_args()
    mpi = MPI.COMM_WORLD
    if args.backend == "dense" and mpi.size != 1:
        raise ValueError("Reference dense projector only in MPI=1")
    run(args.model, args.backend)


if __name__ == "__main__":
    main()
