# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Issue #39: compare production IFunction/IJacobian callback cost.

This tests an assembled 2-D nonlinear FE mass with two independent
dt_variables selectors; no TS solve or MUMPS factorization is timed.
The A/B calls use the SAME actual PETSc arrays and GetFEM model.
Reports max wall time across ranks and independently verifies residual
and Jacobian-vector parity before benchmarking.
"""

import argparse
import json
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path
from unittest.mock import patch

import numpy as np
from mpi4py import MPI
from petsc4py import PETSc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
sys.path.insert(0,str(ROOT/"sandbox"))

import scrimp as S
from probe_partial_dt_mass_native import (
    AuditTS, build_system, distributed_vector,
)


def actual_local(array):
    data=np.asarray(array)
    if np.iscomplexobj(data):
        if float(np.max(np.abs(data.imag),initial=0.))>1e-12:
            raise FloatingPointError("Unexpected imaginary FE values")
        data=data.real
    return np.asarray(data,dtype=float).copy()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--mesh-size",type=float,default=.1)
    parser.add_argument("--repetitions",type=int,default=15)
    args=parser.parse_args()
    mpi=MPI.COMM_WORLD
    root=mpi.bcast(
        tempfile.mkdtemp(prefix="scrimp-issue39-callbacks-",dir=os.getcwd())
        if mpi.rank==0 else None,root=0
    )
    try:
        system=build_system(
            Path(root)/"mesh",mixed_mass=True,
            mesh_size=args.mesh_size,
        )
        model=system.gf_model
        state=actual_local(model.from_variables())
        n=len(state)
        rate=np.zeros(n)
        direction=np.zeros(n)
        for name,value,delta in (("h",.7,.03),("p",.4,-.02)):
            i,count=map(int,model.interval_of_variable(name))
            rate[i:i+count]=value
            direction[i:i+count]=delta
        state_vector=distributed_vector(system.rhs,state)
        rate_vector=distributed_vector(system.rhs,rate)
        variation_vector=distributed_vector(system.rhs,direction)
        residual=system.rhs.duplicate()
        jacobian=system.tangent_mass.duplicate(copy=True)
        ts=AuditTS()
        shift=.6
        times={}
        outputs={}
        try:
            for mode in ("0","1"):
                with patch.dict(
                    os.environ,{"SCRIMP_NONLINEAR_MASS_WEAK":mode}
                ):
                    def ifunction():
                        system.IFunction(
                            None,0.,state_vector,rate_vector,residual
                        )
                    def ijacobian():
                        system.IJacobian(
                            ts,0.,state_vector,rate_vector,
                            shift,jacobian,jacobian,
                        )
                    # Correctness is checked before any performance
                    # comparison, including the production PETSc J.
                    ifunction()
                    own_residual=actual_local(
                        residual.getArray(readonly=True)
                    )
                    ijacobian()
                    jv=variation_vector.duplicate()
                    try:
                        jacobian.mult(variation_vector,jv)
                        own_jacobian=actual_local(
                            jv.getArray(readonly=True)
                        )
                    finally:
                        jv.destroy()
                    outputs[mode]=(own_residual,own_jacobian)
                    for name,callback in (
                        ("IFunction",ifunction),("IJacobian",ijacobian)
                    ):
                        for _ in range(3):
                            callback()
                        mpi.Barrier()
                        begin=time.perf_counter()
                        for _ in range(args.repetitions):
                            callback()
                        secs=time.perf_counter()-begin
                        times[(mode,name)]=float(
                            mpi.allreduce(secs,op=MPI.MAX)
                        )
                        mpi.Barrier()
            residual_difference=float(mpi.allreduce(
                float(np.max(
                    np.abs(outputs["0"][0]-outputs["1"][0]),
                    initial=0.,
                )),op=MPI.MAX,
            ))
            jacobian_difference=float(mpi.allreduce(
                float(np.max(
                    np.abs(outputs["0"][1]-outputs["1"][1]),
                    initial=0.,
                )),op=MPI.MAX,
            ))
            assert residual_difference<1e-10,residual_difference
            assert jacobian_difference<1e-8,jacobian_difference
            assert getattr(system,"_weak_mass_backend",None) is not None
            results={
                "mpi_ranks":mpi.size,
                "dofs":n,
                "mesh_size":args.mesh_size,
                "repetitions":args.repetitions,
                "max_abs_residual_difference":residual_difference,
                "max_abs_jacobian_action_difference":jacobian_difference,
                "measurements":{
                    phase:{
                        "matrix_seconds":times[("0",phase)],
                        "weak_seconds":times[("1",phase)],
                        "speedup":times[("0",phase)]/max(
                            times[("1",phase)],1e-30
                        ),
                    } for phase in ("IFunction","IJacobian")
                },
                "timing_scope":"production_callbacks_only_not_full_TS",
            }
            if mpi.rank==0:
                print(
                    "PASS_ISSUE39_NATIVE_CALLBACK_BENCHMARK "
                    +json.dumps(results,sort_keys=True),
                    flush=True,
                )
        finally:
            ts.ksp.destroy()
            state_vector.destroy()
            rate_vector.destroy()
            variation_vector.destroy()
            residual.destroy()
            jacobian.destroy()
    finally:
        mpi.Barrier()
        if mpi.rank==0:
            shutil.rmtree(root)


if __name__=="__main__":
    main()
