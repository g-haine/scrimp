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
    polish_bordered_null_bases,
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



class BorderedKernelPolishing(unittest.TestCase):
    """Polish both nullspaces of nonnormal A from imperfect EPS-like input."""

    def test_nonnormal_two_null_directions_are_refined(self):
        # A is nonnormal; its left/right nullspaces are different.
        aa=make_a([(0,0,2.),(1,1,3.),(2,0,1.)])
        keep=[]
        try:
            e0=np.array([1.,0.,0.,0.])
            e1=np.array([0.,1.,0.,0.])
            e2=np.array([0.,0.,1.,0.])
            e3=np.array([0.,0.,0.,1.])
            true_left=np.array([-1.,0.,2.,0.])/np.sqrt(5.)
            delta=1e-7
            right_approx=e2+delta*e0
            right_approx/=np.linalg.norm(right_approx)
            left_approx=true_left+delta*e1
            left_approx/=np.linalg.norm(left_approx)
            w=[make_vec(aa,left_approx,True),
               make_vec(aa,e3,True)]
            v=[make_vec(aa,right_approx,False),
               make_vec(aa,e3,False)]
            keep.extend(w+v)
            before=aa.createVecLeft()
            keep.append(before)
            aa.mult(v[0],before)
            self.assertGreater(float(before.norm()),1e-8)
            refined_w,refined_v,report=polish_bordered_null_bases(
                aa,w,v,keep)
            self.assertEqual(len(refined_w),2)
            self.assertEqual(len(refined_v),2)
            self.assertEqual(report["nullity"],2)
            self.assertTrue(report["transpose_solve_used"])
            self.assertGreater(report["pre_null_max_defect"],1e-8)
            self.assertLess(report["post_null_max_defect"],1e-11)
            self.assertLess(report["bordered_max_defect"],1e-11)
            for basis,left in ((refined_v,False),
                               (refined_w,True)):
                self.assertEqual(len(basis),2)
                for vector in basis:
                    # Canonical directions are tested via original
                    # A/A.T null residual; arbitrary orthogonal basis
                    # rotations are equally valid.
                    product=aa.createVecRight() if left else aa.createVecLeft()
                    keep.append(product)
                    if left:
                        aa.multTranspose(vector,product)
                    else:
                        aa.mult(vector,product)
                    self.assertLess(float(product.norm()),1e-11)
                for i in range(len(basis)):
                    for j in range(len(basis)):
                        gij=complex(basis[i].dot(basis[j]))
                        self.assertLess(
                            abs(gij-(1. if i==j else 0.)),1e-9)
            if PETSc.COMM_WORLD.getRank()==0:
                print(
                    "PASS_ISSUE43_BORDERED_KERNEL_POLISH "
                    f"MPI={PETSc.COMM_WORLD.getSize()} "
                    f"before={report['pre_null_max_defect']:.3e} "
                    f"after={report['post_null_max_defect']:.3e}",
                    flush=True)
        finally:
            for obj in reversed(keep):
                obj.destroy()
            aa.destroy()

    def test_poorly_conditioned_nonnormal_kernel_is_polished(self):
        # PFEM-like small nonzero singular value and ~1e-10
        # spurious nullspace leakage, independent of the tank model.
        gap=3.45237807e-5
        aa=make_a([(0,0,1.),(1,1,gap),(2,0,.2)])
        keep=[]
        try:
            e1=np.array([0.,1.,0.,0.])
            e2=np.array([0.,0.,1.,0.])
            e3=np.array([0.,0.,0.,1.])
            left0=np.array([-.2,0.,1.,0.])/np.sqrt(1.04)
            v0=e2+5.e-6*e1
            v0/=np.linalg.norm(v0)
            w0=left0+2.e-6*e1
            w0/=np.linalg.norm(w0)
            w=[make_vec(aa,w0,True),make_vec(aa,e3,True)]
            v=[make_vec(aa,v0,False),make_vec(aa,e3,False)]
            keep.extend(w+v)
            polished_w,polished_v,diagnostic=polish_bordered_null_bases(
                aa,w,v,keep)
            self.assertEqual(len(polished_w),2)
            self.assertEqual(len(polished_v),2)
            self.assertGreater(diagnostic["pre_null_max_defect"],1.e-10)
            self.assertLess(diagnostic["post_null_max_defect"],1.e-11)
            self.assertLess(diagnostic["bordered_max_defect"],1.e-11)
            if PETSc.COMM_WORLD.getRank()==0:
                print(
                    "PASS_ISSUE43_POLISH_CLUSTERED_GAP "
                    f"MPI={PETSc.COMM_WORLD.getSize()} "
                    f"before={diagnostic['pre_null_max_defect']:.3e} "
                    f"after={diagnostic['post_null_max_defect']:.3e}",
                    flush=True)
        finally:
            for obj in reversed(keep):
                obj.destroy()
            aa.destroy()

    def test_rank_zero_is_noop(self):
        aa=make_a([(0,0,2.),(1,1,3.),(2,2,4.),(3,3,5.)])
        try:
            w,v,report=polish_bordered_null_bases(aa,[],[],[])
            self.assertEqual(w,[])
            self.assertEqual(v,[])
            self.assertEqual(report["nullity"],0)
            self.assertFalse(report["transpose_solve_used"])
        finally:
            aa.destroy()

if __name__=="__main__":
    unittest.main(verbosity=2)
