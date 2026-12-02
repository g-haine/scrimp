# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Issue #39: NATIVE non-invasive GetFEM Diff weak-mass feasibility audit.

Compare the released per-brick (DQ)P*zd PETSc mass action with GetFEM's
automatic weak directional derivative, on the same nonlinear mixed
two-brick problem, including the exact implicit TS Jacobian shift.

This deliberately DOES NOT alter the production IFunction/IJacobian.
"""

import os
import shutil
import sys
import tempfile
from pathlib import Path

import getfem as gf
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "sandbox"))

from probe_partial_dt_mass_native import build_system
from scrimp.utils.weak_mass_expression import lower_simple_selective_mass
from scrimp.utils.linalg import convert_gmm_to_petsc


def real(values, label):
    values = np.asarray(values)
    if np.iscomplexobj(values):
        assert np.max(np.abs(values.imag), initial=0.) < 1e-12, label
        values = values.real
    return np.asarray(values, dtype=float).ravel().copy()


def mass_action(system, state, rate):
    """Use the REAL current SCRIMP selective nonlinear mass assembly."""
    n = len(state)
    system.gf_model.set_time(0.)
    system.gf_model.to_variables(state.copy())
    system.assemble_nl_mass()
    z = system.tangent_mass.createVecRight()
    f = system.tangent_mass.createVecLeft()
    try:
        lo, hi = z.getOwnershipRange()
        if hi > lo:
            z.setValues(np.arange(lo, hi, dtype=PETSc.IntType),
                        rate[lo:hi])
        z.assemble()
        system.tangent_mass.mult(z, f)
        first,last = f.getOwnershipRange()
        result = np.zeros(n)
        for start,end,chunk in MPI.COMM_WORLD.allgather(
            (first,last,real(f.getArray(readonly=True),"mass_action"))
        ):
            result[start:end] = chunk
        return result
    finally:
        z.destroy()
        f.destroy()


def run():
    mpi = MPI.COMM_WORLD
    root = mpi.bcast(
        tempfile.mkdtemp(prefix="scrimp-exact-mass-",dir=os.getcwd())
        if mpi.rank == 0 else None,root=0
    )
    try:
        mass_case=os.environ.get("SCRIMP_ISSUE39_MASS_CASE","polynomial")
        if mass_case not in ("polynomial","rational"):
            raise ValueError("SCRIMP_ISSUE39_MASS_CASE must be polynomial or rational")
        h_primitive=("1/h*Test_h" if mass_case=="rational" else None)
        system = build_system(
            Path(root)/"mesh",mixed_mass=True,h_mass_form=h_primitive
        )
        model = system.gf_model
        n = int(model.nbdof())
        initial = real(model.from_variables(),"state")
        intervals = {}
        for name in ("h","p"):
            start,count=map(int,model.interval_of_variable(name))
            intervals[name] = slice(start,start+count)
        rate=np.zeros(n)
        rate[intervals["h"]]=.7
        rate[intervals["p"]]=.4
        variation=np.zeros(n)
        variation[intervals["h"]]=.03
        variation[intervals["p"]]=-.02
        shift=.6
        eps=1e-6

        # Create directional data in exactly the FE spaces of each
        # selected dynamic state. The rate data are CONSTANT when
        # GetFEM differentiates with respect to the model unknowns.
        for var in ("h","p"):
            mf=model.mesh_fem_of_variable(var)
            model.add_initialized_fem_data(
                "issue39Rate_"+var,mf,rate[intervals[var]]
            )
            model.add_initialized_fem_data(
                "issue39Base_"+var,mf,initial[intervals[var]]
            )
        model.add_initialized_data("issue39Shift",[shift])

        # Two independent selectors: Q_h=h² Test_h, Q_p=hp Test_p.
        # The expressions below are an INDEPENDENT analytic oracle
        # for these particular two bricks, not a purported general
        # parser for the public Brick API.
        # SCRIMP negates flow-position bricks in GetFEM.
        # At z=base the shift terms vanish; automatic GetFEM tangent
        # contains both the exact mass Hessian and shift*mass.
        # Strict, generic and GUARDED weak-form lowering: each brick
        # retains a single test factor, while Diff acts only on its
        # coefficient. All other GWFL expressions must fall back.
        h_coefficient=("-1/(h*h)" if mass_case=="rational" else "2*h")
        from_h=lower_simple_selective_mass(
            h_primitive or "h*h*Test_h",("h",),
        )
        from_p=lower_simple_selective_mass(
            "h*p.Test_p",("p",),
        )
        assert from_h is not None and from_p is not None
        expr=f"({from_h}) + ({from_p})"
        model.set_time(0.)
        model.to_variables(initial.copy())
        mim = system.domain._int_method[0]
        direct = real(gf.asm("generic",mim,1,expr,1,model),
                      "direct weak mass")
        previous=mass_action(system,initial,rate)
        # Independent analytic weak forms for this TWO-BRICK PROBE
        # only. Production optimization must NEVER assume a special
        # formula or normalize an unexplained factor by hand.
        analytic=real(gf.asm(
            "generic",mim,1,
            f"-(({h_coefficient})*issue39Rate_h*Test_h"
            " + h*issue39Rate_p.Test_p)",1,model
        ),"analytic weak mass")
        print(
            f"ISSUE39 analytic control: ||analytic-PETSc||="
            f"{np.linalg.norm(analytic-previous):.12e} "
            f"||Diff-analytic||={np.linalg.norm(direct-analytic):.12e} "
            f"||analytic||={np.linalg.norm(analytic):.12e}",
            flush=True,
        )
        errF=float(np.linalg.norm(direct-previous))
        for name in ("h","p"):
            block=intervals[name]
            a,b=direct[block],previous[block]
            print(f"ISSUE39 block {name}: ||Diff||={np.linalg.norm(a):.12e} "
                  f"||PETSc||={np.linalg.norm(b):.12e} "
                  f"||Diff-PETSc||={np.linalg.norm(a-b):.12e} "
                  f"||Diff+PETSc||={np.linalg.norm(a+b):.12e}",flush=True)
        print(f"ISSUE39 direct residual: n={n}, MPI={mpi.size}, "
              f"||DiffQ - MPzd||={errF:.12e} "
              f"||Diff||={np.linalg.norm(direct):.9e} "
              f"||PETSc||={np.linalg.norm(previous):.9e}",flush=True)
        assert errF < 1e-10*max(1.,np.linalg.norm(previous)),errF

        # Assembly of order 2 = GetFEM exact tangent; no finite
        # differences of GetFEM matrices. Test it against an
        # INDEPENDENT centered directional derivative of the existing
        # physical selective mass action, including TS shift.
        model.to_variables(initial.copy())
        matrix = gf.asm("generic",mim,2,expr,1,model)
        # Compare *distributed* PETSc operators. GetFEM generic matrix
        # assembly on its own does not use PETSc ownership rules:
        # the same qualified bridge must consolidate and partition the
        # symbolic tangent before multiplying by a distributed vector.
        scratch=system.tangent_mass.duplicate(copy=True)
        try:
            convert_gmm_to_petsc(
                matrix,scratch,profiler=system.profiler,
                profile_label="issue39.direct_weak.getfem_to_petsc",
                distributed_coo_eligible=True,
            )
            dv=scratch.createVecRight()
            jv=scratch.createVecLeft()
            try:
                lo,hi=dv.getOwnershipRange()
                dv.setValues(
                    np.arange(lo,hi,dtype=PETSc.IntType),
                    variation[lo:hi],
                )
                dv.assemble()
                scratch.mult(dv,jv)
                start,end=jv.getOwnershipRange()
                exact=np.zeros(n)
                for first,last,part in mpi.allgather(
                    (start,end,real(
                        jv.getArray(readonly=True),
                        "exact GetFEM distributed matrix action",
                    ))
                ):
                    exact[first:last]=part
            finally:
                dv.destroy()
                jv.destroy()
        finally:
            scratch.destroy()
        f_plus=mass_action(
            system,initial+eps*variation,rate+eps*shift*variation
        )
        f_minus=mass_action(
            system,initial-eps*variation,rate-eps*shift*variation
        )
        reference=(f_plus-f_minus)/(2*eps)
        errJ=float(np.linalg.norm(exact-reference))
        tolJ=2e-8*max(1.,np.linalg.norm(reference))
        print(f"ISSUE39 direct Jacobian: n={n}, MPI={mpi.size}, "
              f"||Jexact*v - dFfd||={errJ:.12e} / {tolJ:.12e}",
              flush=True)
        assert errJ < tolJ,(errJ,tolJ)
        if mpi.rank == 0:
            print("PASS_ISSUE39_GETFEM_DIFF_DIRECT_MASS "
                  f"case={mass_case} ranks={mpi.size} dofs={n} "
                  f"residual={errF:.6e} tangent={errJ:.6e}",flush=True)
    finally:
        mpi.Barrier()
        if mpi.rank == 0:
            shutil.rmtree(root)


if __name__ == "__main__":
    run()
