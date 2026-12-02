# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Native GetFEM/PETSc regression for h*dt(p), not dt(h*p).

Run this test in the v1.3.0 numerical Docker with THIS BRANCH's SCRIMP
sources on PYTHONPATH. This test assembles original GetFEM operators and
the real production PETSc IFunction/IJacobian. No physical TS is run.
"""

import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
from unittest.mock import patch

import numpy as np
from mpi4py import MPI
from petsc4py import PETSc

# Native sandbox scripts must load the checked-out source, never the
# image's installed wheel. Otherwise the tests miss the proposed patch.
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import scrimp as S

if Path(S.__file__).resolve().parents[1] != ROOT:
    raise RuntimeError(
        f"Native SCRIMP probe imported {S.__file__} instead of {ROOT}"
    )


def distributed_vector(template, values):
    out = template.duplicate()
    lo, hi = out.getOwnershipRange()
    out.getArray()[:] = np.asarray(values[lo:hi])
    return out


def build_system(mesh_dir, *, mixed_mass=False, h_mass_form=None,
                 mesh_size=.35, lumped_mass=False):
    sys = S.DPHS("real")
    sys.set_domain(S.Domain(
        "Rectangle", {"L": 1., "l": .5, "h": float(mesh_size)},
        mesh_output_dir=mesh_dir,
    ))
    h = S.State("h", "height", "scalar-field")
    p = S.State("p", "momentum", "vector-field")
    sys.add_state(h)
    sys.add_state(p)
    sys.add_costate(S.CoState("e_h", "height effort", h))
    sys.add_costate(S.CoState("e_p", "velocity effort", p))
    sys.add_FEM(S.FEM("h", 1, FEM="CG"))
    sys.add_FEM(S.FEM("p", 1, FEM="CG"))
    if lumped_mass:
        # A true GetFEM global (not FEM) state; this is the model class
        # of the lumped 'om' mass reported by the independent team.
        om = S.State("om", "global rotational moment", "lumped")
        sys.add_state(om)
        sys.add_costate(S.CoState("e_om", "angular velocity", om))
        sys.add_lumped_port("om")
        sys.gf_model.add_macro("ell", "1.0")
        sys.add_brick(S.Brick(
            "M_om", "om*om*Test_om/ell", [1],
            dt=True, linear=False, position="flow",
            dt_variables=("om",),
        ))
    if mixed_mass:
        # A second nonlinear mass brick with an INDEPENDENT selector:
        # Q_h=h*h, dt_variables=(h,), alongside Q_p=h*p, selector (p,).
        sys.add_brick(S.Brick(
            "M_h", h_mass_form or "h*h*Test_h", [1], dt=True, linear=False,
            position="flow", dt_variables=("h",),
        ))
    else:
        sys.add_brick(S.Brick(
            "M_h", "h*Test_h", [1], dt=True, position="flow",
        ))
    sys.add_brick(S.Brick(
        "M_p", "h*p.Test_p", [1], dt=True, linear=False,
        position="flow", dt_variables=("p",),
    ))
    sys.set_initial_value("h", "2.")
    sys.set_initial_value("p", "[1., -0.5]")
    if lumped_mass:
        sys.set_initial_value("om", 1.5)
    sys.set_time_scheme(
        ts_type="cn", t_0=0., t_f=.01, dt=.01, dt_save=.01,
        init_step=False, ts_adapt_type="none",
        ksp_type="preonly", pc_type="lu",
        pc_factor_mat_solver_type="mumps",
    )
    sys.set_linear_flags()
    sys.allocate_memory()
    sys.disable_all_bricks()
    sys.gf_model.set_time(0.)
    sys.gf_model.first_iter()
    sys.assemble_mass()
    sys.assemble_nl_mass()
    sys.assemble_stiffness()
    sys.assemble_nl_stiffness()
    sys.assemble_rhs()
    return sys


class AuditTS:
    def __init__(self):
        self.ksp = PETSc.KSP().create(comm=PETSc.COMM_WORLD)
        self.ksp.setType("preonly")
        self.ksp.getPC().setType("none")

    def getSNES(self):
        return self

    def getKSP(self):
        return self.ksp

    def getStepNumber(self):
        return 0


def main():
    mpi = MPI.COMM_WORLD
    # A single shared native mesh directory is mandatory for MPI:
    # independent per-rank TemporaryDirectory paths cannot be imported.
    work = mpi.bcast(
        tempfile.mkdtemp(prefix="scrimp-partial-mass-", dir=os.getcwd())
        if mpi.rank == 0 else None,
        root=0,
    )
    try:
        mixed = os.environ.get("SCRIMP_PARTIAL_MASS_MIXED") == "1"
        lumped = os.environ.get("SCRIMP_ISSUE39_LUMPED_MASS") == "1"
        mass_case = os.environ.get("SCRIMP_ISSUE39_MASS_CASE", "polynomial")
        assert mass_case in ("polynomial", "rational")
        sys = build_system(
            Path(work) / "mesh", mixed_mass=mixed,
            h_mass_form=(
                "1/h*Test_h" if mixed and mass_case == "rational" else None
            ),
            lumped_mass=lumped,
        )
        n = int(sys.gf_model.nbdof())
        h_start, h_count = map(int, sys.gf_model.interval_of_variable("h"))
        p_start, p_count = map(int, sys.gf_model.interval_of_variable("p"))
        hidx = slice(h_start, h_start + h_count)
        pidx = slice(p_start, p_start + p_count)
        zdata = np.asarray(sys.gf_model.from_variables(), dtype=float).copy()
        if np.max(abs(zdata[pidx])) < .1:
            raise RuntimeError("The reference momentum is unexpectedly zero")

        def mat_action(mat, derivative):
            vec = distributed_vector(sys.rhs, derivative)
            output = vec.duplicate()
            mat.mult(vec, output)
            lo, hi = output.getOwnershipRange()
            local = (lo, hi, output.getArray().copy())
            pieces = mpi.allgather(local)
            result = np.zeros(n, dtype=float)
            for start, end, values in pieces:
                result[start:end] = np.asarray(values).real
            vec.destroy()
            output.destroy()
            return result

        hdot = np.zeros(n)
        hdot[hidx] = .7
        # This is the decisive physical assertion.
        wrong_impulse = mat_action(sys.tangent_mass, hdot)
        max_leak = float(np.max(np.abs(wrong_impulse[pidx])))
        if max_leak > 1e-10:
            raise RuntimeError(
                f"Wrong nonlinear mass: hdot generated p residual {max_leak}"
            )

        raw = sys.nl_mass.duplicate(copy=True)
        sys._assemble_single_nl_mass_tangent(sys.bricks["M_p"], raw)
        raw_leak = float(np.max(np.abs(mat_action(raw, hdot)[pidx])))
        if raw_leak < 1e-6:
            raise RuntimeError("Negative control failed: raw D(h*p) missed p*hdot")
        raw.destroy()

        pdot = np.zeros(n)
        pdot[pidx] = .4
        selected_flow = mat_action(sys.tangent_mass, pdot)
        selected_norm = float(np.linalg.norm(selected_flow[pidx]))
        if selected_norm < 1e-6:
            raise RuntimeError("Selected h*pdot contribution vanished")

        # Production IFunction/IJacobian finite-difference test:
        # F(z +/- eps v, zd +/- eps shift v) vs J(z,zd,shift)v.
        zd = hdot + pdot
        if lumped:
            i, count = map(int, sys.gf_model.interval_of_variable("om"))
            assert count == 1
            zd[i] = 0.19
        v = np.zeros(n)
        v[hidx] = .031
        v[pidx] = -.023
        if lumped:
            v[i] = .045
        shift = .6
        eps = 2.e-6
        template = sys.rhs

        def residual(x, dx):
            xvec = distributed_vector(template, x)
            dvec = distributed_vector(template, dx)
            fvec = template.duplicate()
            try:
                sys.IFunction(None, 0., xvec, dvec, fvec)
                lo, hi = fvec.getOwnershipRange()
                result = np.zeros(n)
                for start, end, local in mpi.allgather(
                    (lo, hi, fvec.getArray().real.copy())
                ):
                    result[start:end] = local
                return result
            finally:
                xvec.destroy()
                dvec.destroy()
                fvec.destroy()

        f_plus = residual(zdata + eps*v, zd + eps*shift*v)
        f_minus = residual(zdata - eps*v, zd - eps*shift*v)
        finite_diff = (f_plus - f_minus) / (2*eps)
        xvec = distributed_vector(template, zdata)
        dvec = distributed_vector(template, zd)
        vvec = distributed_vector(template, v)
        J = sys.tangent_mass.duplicate(copy=True)
        ts = AuditTS()
        try:
            sys.IJacobian(ts, 0., xvec, dvec, shift, J, J)
            Jv = mat_action(J, v)
        finally:
            ts.ksp.destroy()
            xvec.destroy()
            dvec.destroy()
            vvec.destroy()
            J.destroy()

        error = float(
            np.linalg.norm(Jv-finite_diff) /
            max(1., np.linalg.norm(finite_diff))
        )
        if error > 2e-5:
            raise RuntimeError(f"Native nonlinear mass IJacobian error {error}")
        if os.environ.get("SCRIMP_ISSUE39_OPT_IN_WEAK") == "1":
            # Compare the NEW production IFunction/IJacobian callback
            # against the OLD callback at the same nonzero (z,zd,sig).
            # Explicitly ensure there are ZERO nonlinear mass matrix
            # assemblies in either weak callback.
            reference_f = residual(zdata, zd)
            with patch.dict(
                os.environ, {"SCRIMP_NONLINEAR_MASS_WEAK": "1"}
            ):
                with patch.object(
                    sys, "assemble_nl_mass", wraps=sys.assemble_nl_mass
                ) as assembled_mass:
                    candidate_f = residual(zdata, zd)
                    xweak = distributed_vector(template, zdata)
                    dweak = distributed_vector(template, zd)
                    jweak = sys.tangent_mass.duplicate(copy=True)
                    tsweak = AuditTS()
                    try:
                        sys.IJacobian(
                            tsweak, 0., xweak, dweak, shift, jweak, jweak
                        )
                        candidate_Jv = mat_action(jweak, v)
                    finally:
                        tsweak.ksp.destroy()
                        xweak.destroy()
                        dweak.destroy()
                        jweak.destroy()
                    print(
                        "ISSUE39 native opt-in diagnosis: "
                        f"mass_assemblies={assembled_mass.call_count} "
                        f"weak_backend={type(getattr(sys, '_weak_mass_backend', None)).__name__} "
                        f"weak_checked={getattr(sys, '_weak_mass_backend_checked', False)} "
                        f"phase={getattr(sys, '_profile_phase', None)} "
                        f"linear_mass={sys.linear_mass} "
                        f"weak_env={os.environ.get('SCRIMP_NONLINEAR_MASS_WEAK')} "
                        f"residual_mode={os.environ.get('SCRIMP_NONLINEAR_RESIDUAL_FORM')} "
                        f"jac_mode={os.environ.get('SCRIMP_NONLINEAR_MASS_JACOBIAN')}",
                        flush=True,
                    )
                    assert assembled_mass.call_count == 0, (
                        "Weak IFunction/IJacobian unexpectedly assembled "
                        "a nonlinear mass matrix"
                    )
                assert sys._weak_mass_backend is not None, (
                    "Weak mass pilot silently fell back to matrices"
                )
            residual_error = float(np.linalg.norm(
                candidate_f - reference_f
            ))
            jacobian_error = float(np.linalg.norm(
                candidate_Jv - finite_diff
            ))
            legacy_jacobian_difference = float(np.linalg.norm(
                candidate_Jv - Jv
            ))
            if residual_error > 1e-10:
                raise RuntimeError(
                    "Weak native IFunction disagreement: "
                    f"{residual_error:.9e}"
                )
            if jacobian_error > 2e-7:
                raise RuntimeError(
                    "Weak native IJacobian directional disagreement: "
                    f"{jacobian_error:.9e}"
                )
            if mpi.rank == 0:
                print(
                    "PASS_ISSUE39_WEAK_MASS_PRODUCTION_CALLBACKS "
                    f"case={mass_case} ranks={mpi.size} dofs={n} "
                    f"lumped={int(lumped)} "
                    f"residual={residual_error:.12e} "
                    f"jacobian_fd={jacobian_error:.12e} "
                    f"jacobian_vs_legacy={legacy_jacobian_difference:.12e} "
                    f"matrix_mass_assemblies={assembled_mass.call_count}",
                    flush=True,
                )
        if mpi.rank == 0:
            print(json.dumps({
                "status": "PASS_PARTIAL_NONLINEAR_DT_NATIVE",
                "ranks": mpi.size, "dofs": n,
                "mass_configuration": (
                    "two_selective_bricks" if mixed
                    else "one_selective_brick"
                ),
                "spurious_p_hdot": max_leak,
                "negative_control_raw_p_hdot": raw_leak,
                "selected_p_pdot_norm": selected_norm,
                "relative_jacobian_fd_error": error,
                "physical_mass": "h*dt(p)",
            }, indent=2), flush=True)
    finally:
        mpi.Barrier()
        if mpi.rank == 0:
            shutil.rmtree(work)


if __name__ == "__main__":
    main()
