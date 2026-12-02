# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Issue #39: isolated *mass action* cost, GetFEM/PETSc, with MPI parity.

Measures two ways to compute the SAME nonlinear physical mass action:
(a) current full selective mass assembly, GetFEM-to-PETSc transfer,
    CSR column filtering and PETSc mass matrix-vector multiplication;
(b) direct order-1 GetFEM weak-vector assembly with rate FEM data.

The expression is explicitly derived ONLY for the two test bricks.
This benchmark does not implement a general GWFL compiler and must
not be extrapolated to a full TS solve or other brick families.
"""

import argparse
import json
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

import getfem as gf
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
sys.path.insert(0,str(ROOT/"sandbox"))

from probe_partial_dt_mass_native import build_system


def real(v):
    x=np.asarray(v)
    if np.iscomplexobj(x):
        if float(np.max(np.abs(x.imag),initial=0.))>1e-12:
            raise FloatingPointError("Unexpected imaginary mass coefficients")
        x=x.real
    return np.asarray(x,dtype=np.float64).ravel().copy()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--mesh-size",type=float,default=.1)
    parser.add_argument("--iterations",type=int,default=30)
    parser.add_argument("--case",choices=("polynomial","rational"),
                        default="polynomial")
    args=parser.parse_args()
    mpi=MPI.COMM_WORLD
    directory=mpi.bcast(
        tempfile.mkdtemp(prefix="scrimp-issue39-cost-",dir=os.getcwd())
        if mpi.rank==0 else None,root=0
    )
    try:
        system=build_system(
            Path(directory)/"mesh",
            mixed_mass=True,
            h_mass_form=(
                "1/h*Test_h" if args.case=="rational" else None
            ),
            mesh_size=args.mesh_size,
        )
        model=system.gf_model
        state=real(model.from_variables())
        n=len(state)
        rate=np.zeros(n)
        for name,value in (("h",.7),("p",.4)):
            start,count=map(int,model.interval_of_variable(name))
            rate[start:start+count]=value
            model.add_initialized_fem_data(
                "issue39Rate_"+name,
                model.mesh_fem_of_variable(name),
                rate[start:start+count],
            )
        expr=(
            "-(-1/(h*h)*issue39Rate_h*Test_h"
            " + h*issue39Rate_p.Test_p)"
            if args.case=="rational" else
            "-(2*h*issue39Rate_h*Test_h"
            " + h*issue39Rate_p.Test_p)"
        )
        mim=system.domain._int_method[0]
        vector=system.tangent_mass.createVecRight()
        product=system.tangent_mass.createVecLeft()
        lo,hi=vector.getOwnershipRange()
        if hi>lo:
            vector.setValues(
                np.arange(lo,hi,dtype=PETSc.IntType),rate[lo:hi]
            )
        vector.assemble()

        def existing():
            model.set_time(0.)
            model.to_variables(state.copy())
            system.assemble_nl_mass()
            system.tangent_mass.mult(vector,product)
            return product

        def direct():
            model.set_time(0.)
            model.to_variables(state.copy())
            return real(gf.asm("generic",mim,1,expr,1,model))

        # Verify equality BEFORE timing.
        old=existing()
        first,last=old.getOwnershipRange()
        old_owned=real(old.getArray(readonly=True))
        new=direct()
        local_err=float(np.max(
            np.abs(old_owned-new[first:last]),initial=0.
        ))
        err=float(mpi.allreduce(local_err,op=MPI.MAX))
        norm=float(mpi.allreduce(
            float(np.dot(old_owned,old_owned)),op=MPI.SUM
        ))**.5
        assert err < 1e-11*max(1.,norm),(err,norm)

        warmup=3
        t_by_case={}
        for label,function in (("matrix_then_mult",existing),
                               ("weak_vector",direct)):
            for _ in range(warmup):
                function()
            mpi.Barrier()
            start=time.perf_counter()
            for _ in range(args.iterations):
                function()
            elapsed=time.perf_counter()-start
            t_by_case[label]=float(mpi.allreduce(elapsed,op=MPI.MAX))
            mpi.Barrier()
        product.destroy()
        vector.destroy()
        row={
            "case":args.case,
            "mesh":args.mesh_size,
            "dofs":n,
            "mpi_ranks":mpi.size,
            "repetitions":args.iterations,
            "max_abs_action_error":err,
            "matrix_then_mult_seconds":t_by_case["matrix_then_mult"],
            "direct_weak_seconds":t_by_case["weak_vector"],
            "action_speedup":t_by_case["matrix_then_mult"]/max(
                t_by_case["weak_vector"],1e-30
            ),
            "measurement_scope":"nonlinear mass action only, not a TS solve",
        }
        if mpi.rank==0:
            print("PASS_ISSUE39_NATIVE_MASS_ACTION_BENCHMARK "
                  +json.dumps(row,sort_keys=True),flush=True)
    finally:
        mpi.Barrier()
        if mpi.rank==0:
            shutil.rmtree(directory)


if __name__=="__main__":
    main()
