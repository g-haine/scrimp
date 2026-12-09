# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Native PETSc/MUMPS bordered algebraic rates: MPI 1/2/4.

No physical model or mesh is imported. The tests exercise true native
distributed assembly/layouts, two distinct nullspaces, rank zero,
the gauge V.T*adot=0, and a deliberately incompatible RHS (must fail).
"""
import unittest
import numpy as np
from petsc4py import PETSc

from scrimp.utils.rank_reduced_distributed import (
    UnsupportedDistributedRankReduction,
)
from scrimp.utils.rank_reduced_algebraic_bordered import (
    reconstruct_bordered_algebraic_rate,
)


def make_a(entries):
    a=PETSc.Mat().createAIJ([4,4],nnz=3,comm=PETSc.COMM_WORLD)
    a.setUp()
    lo,hi=a.getOwnershipRange()
    for i,j,value in entries:
        if lo<=i<hi:
            a.setValue(i,j,value)
    a.assemble()
    return a


def make_vec(a, values, left=True):
    v=a.createVecLeft() if left else a.createVecRight()
    lo,hi=v.getOwnershipRange()
    v.set(0.)
    for i in range(lo,hi):
        if values[i]!=0:
            v.setValue(i,values[i])
    v.assemble()
    return v


class BorderedAlgebraicRates(unittest.TestCase):
    def exercise(self, name, entries, left_bases, right_bases,
                 expected_rate, incompatible=False):
        a=make_a(entries)
        keep=[]
        try:
            w=[make_vec(a,x,True) for x in left_bases]
            v=[make_vec(a,x,False) for x in right_bases]
            keep.extend(w)
            keep.extend(v)
            rhs_values=np.zeros(4,dtype=float)
            for i,j,value in entries:
                rhs_values[i]+=value*expected_rate[j]
            if incompatible:
                rhs_values[3]+=1.
            rhs=make_vec(a,rhs_values,True)
            keep.append(rhs)
            if incompatible:
                with self.assertRaisesRegex(
                        UnsupportedDistributedRankReduction,
                        "Original Jaa algebraic rate reconstruction failed"):
                    reconstruct_bordered_algebraic_rate(a,rhs,w,v,keep)
                return
            result,info=reconstruct_bordered_algebraic_rate(a,rhs,w,v,keep)
            error=result.copy()
            keep.append(error)
            ref=make_vec(a,expected_rate,False)
            keep.append(ref)
            error.axpy(-1.,ref)
            self.assertLess(float(error.norm()),1e-10,
                            (name,float(error.norm()),info))
            self.assertLess(info["original_algebraic_residual_l2"],1e-10)
            self.assertLess(info["bordered_residual_l2"],1e-10)
            self.assertLess(info["right_gauge_max_abs"],1e-10)
            self.assertEqual(info["nullity"],len(w))
            self.assertEqual(info["matrix_size"],4+len(w))
            self.assertEqual(info["backend"],"bordered_mumps")
            if PETSc.COMM_WORLD.getRank()==0:
                print(f"PASS_ISSUE43_BORDERED_RATE {name}: "
                      f"MPI={PETSc.COMM_WORLD.getSize()} "
                      f"original={info['original_algebraic_residual_l2']:.3e} "
                      f"gauge={info['right_gauge_max_abs']:.3e}",flush=True)
        finally:
            for obj in reversed(keep):
                obj.destroy()
            a.destroy()

    def test_diagonal_nullity_two(self):
        e2=np.array([0.,0.,1.,0.])
        e3=np.array([0.,0.,0.,1.])
        self.exercise("diagonal",[(0,0,2.),(1,1,3.)],
                      [e2,e3],[e2,e3],
                      np.array([1.,2.,0.,0.]))

    def test_nonnormal_distinct_kernels(self):
        e2=np.array([0.,0.,1.,0.])
        e3=np.array([0.,0.,0.,1.])
        left=np.array([-1.,0.,2.,0.])/np.sqrt(5.)
        entries=[(0,0,2.),(1,1,3.),(2,0,1.)]
        self.exercise("nonnormal",entries,[left,e3],[e2,e3],
                      np.array([1.,2.,0.,0.]))

    def test_regular_rank_zero(self):
        entries=[(0,0,2.),(1,1,3.),(2,2,4.),(3,3,5.)]
        self.exercise("regular",entries,[],[],
                      np.array([1.,2.,3.,4.]))

    def test_incompatible_rhs_fails_original_residual(self):
        e2=np.array([0.,0.,1.,0.])
        e3=np.array([0.,0.,0.,1.])
        self.exercise("incompatible",[(0,0,2.),(1,1,3.)],
                      [e2,e3],[e2,e3],
                      np.array([1.,2.,0.,0.]),incompatible=True)


if __name__=="__main__":
    unittest.main(verbosity=2)
