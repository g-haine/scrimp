# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Issue #43: offline numerical rank rules and native MPI/SLEPc smoke.

Offline: python tests/test_rank_reduced_distributed.py
Native:  mpiexec -n 2 python tests/test_rank_reduced_distributed.py --native-smoke
No SCRIMP solver, mesh, or physical PDE is used in this SLEPc/API gate.
"""

import argparse
import ast
import unittest
from pathlib import Path
import numpy as np

SOURCE=Path(__file__).resolve().parents[1]/'scrimp/utils/rank_reduced_distributed.py'
if not SOURCE.exists():
    SOURCE=Path(__file__).with_name('rank_reduced_distributed.py')
TREE=ast.parse(SOURCE.read_text())
ENV={'np':np,'os':__import__('os')}
for node in TREE.body:
    if isinstance(node,ast.ClassDef) and node.name=='UnsupportedDistributedRankReduction':
        exec(compile(ast.Module(body=[node],type_ignores=[]),str(SOURCE),'exec'),ENV)
for node in TREE.body:
    if isinstance(node,ast.FunctionDef) and node.name in ('rank_options','index_layout',
                                                          '_check_certificate','_real_scalar',
                                                          '_small_singular_vectors',
                                                          '_orthonormalize_null_basis',
                                                          '_certify_null_bases'):
        exec(compile(ast.Module(body=[node],type_ignores=[]),str(SOURCE),'exec'),ENV)


class RankRules(unittest.TestCase):
    def test_explicit_rank_zero(self):
        k,cutoff=ENV['_check_certificate']([.1,1.],10.,1e-10,8)
        self.assertEqual(k,0)
        self.assertGreater(cutoff,0)

    def test_two_hidden_constraints(self):
        k,_=ENV['_check_certificate']([1e-14,2e-14,.03,1.],10.,1e-10,8)
        self.assertEqual(k,2)

    def test_refuse_unresolved_nullity(self):
        with self.assertRaisesRegex(ValueError,'not bounded'):
            ENV['_check_certificate']([1e-13,1e-13],10.,1e-10,8)

    def test_refuse_ambiguous_near_cutoff(self):
        with self.assertRaisesRegex(ValueError,'ambiguous'):
            ENV['_check_certificate']([9e-10,.03],10.,1e-10,8)

    def test_svd_explicitly_uses_cyclic_not_default_cross(self):
        """The solver must avoid normal equations for near-zero sigmas."""
        calls = []

        class FakeVec:
            def copy(self):
                return FakeVec()

            def destroy(self):
                pass

        class FakeOperator:
            def getComm(self):
                return 'fake_comm'

            def createVecLeft(self):
                return FakeVec()

            def createVecRight(self):
                return FakeVec()

        class FakeSVD:
            class Type:
                CYCLIC = 'cyclic'

            class Which:
                SMALLEST = 'smallest'

            def create(self, comm):
                calls.append(('create', comm))
                return self

            def setOperator(self, op):
                calls.append('operator')

            def setOptionsPrefix(self, prefix):
                calls.append(('prefix', prefix))

            def setType(self, typ):
                calls.append(('type', typ))

            def setWhichSingularTriplets(self, which):
                calls.append(('which', which))

            def setDimensions(self, *, nsv):
                calls.append(('nsv', nsv))

            def setTolerances(self, **kwargs):
                calls.append('tolerances')

            def setFromOptions(self):
                calls.append('options')

            def solve(self):
                calls.append('solve')

            def getConvergedReason(self):
                return 1

            def getConverged(self):
                return 2

            def getSingularTriplet(self, i, left, right):
                return (0., 2.)[i]

            def destroy(self):
                calls.append('destroy')

        class FakeSLEPc:
            SVD = FakeSVD

        retained = []
        values = ENV['_small_singular_vectors'](
            FakeSLEPc, FakeOperator(), 2, 'scrimp_dae_rank_right_', retained
        )
        np.testing.assert_array_equal(values, [0., 2.])
        self.assertEqual(len(retained), 2)
        self.assertIn(('type', 'cyclic'), calls)
        self.assertLess(calls.index(('type', 'cyclic')), calls.index('options'))

    def test_ambiguity_error_exposes_actual_slepc_values(self):
        with self.assertRaisesRegex(ValueError, 'singular_values='):
            ENV['_check_certificate']([2e-10, .03], 3.64, 1e-10, 8)

    def test_reorthogonalize_nonorthogonal_double_zero_svd(self):
        """A 0.77744 Gram overlap must not invalidate an independent kernel."""
        class Vec:
            def __init__(self, vals):
                self.values = np.array(vals, dtype=float)

            def norm(self):
                return float(np.linalg.norm(self.values))

            def dot(self, other):
                return float(self.values @ other.values)

            def axpy(self, coeff, other):
                self.values += coeff * other.values

            def scale(self, coeff):
                self.values *= coeff

            def destroy(self):
                pass

        class Matrix:
            def __init__(self, values):
                self.values = np.asarray(values, dtype=float)

            def createVecLeft(self):
                return Vec(np.zeros(self.values.shape[0]))

            def createVecRight(self):
                return Vec(np.zeros(self.values.shape[1]))

            def mult(self, source, target):
                target.values[:] = self.values @ source.values

            def multTranspose(self, source, target):
                target.values[:] = self.values.T @ source.values

        # Non-normal, rank-2 Jaa: the left and right kernels differ.
        J = Matrix([[1., 2., 0., 0.],
                    [0., 0., 1., 0.],
                    [0., 0., 0., 0.],
                    [0., 0., 0., 0.]])
        overlap = .77744
        residual = np.sqrt(1 - overlap**2)
        # Right: span{(-2,1,0,0), (0,0,0,1)}.
        v0 = np.array([-2., 1., 0., 0.]) / np.sqrt(5.)
        v1 = np.array([0., 0., 0., 1.])
        # Left: span{e3,e4}; different from the right kernel.
        w0 = np.array([0., 0., 1., 0.])
        w1 = np.array([0., 0., 0., 1.])
        right = [Vec(v0), Vec(overlap*v0 + residual*v1)]
        left = [Vec(w0), Vec(.9*w0 + np.sqrt(.19)*w1)]
        self.assertAlmostEqual(right[0].dot(right[1]), overlap)
        # Before repair, kernel residuals are zero, but Gram fails.
        with self.assertRaisesRegex(ValueError, 'not orthonormal'):
            ENV['_certify_null_bases'](J, left, right, 1e-12)
        lr = ENV['_orthonormalize_null_basis'](left, 'left')
        rr = ENV['_orthonormalize_null_basis'](right, 'right')
        self.assertEqual(len(lr), 2)
        self.assertEqual(len(rr), 2)
        self.assertGreater(rr[1]['independence_ratio'], .6)
        self.assertLess(max(ENV['_certify_null_bases'](J, left, right, 1e-12)), 1e-12)
        np.testing.assert_allclose([[v.dot(z) for z in right] for v in right],
                                   np.eye(2), atol=1e-14)
        np.testing.assert_allclose([[v.dot(z) for z in left] for v in left],
                                   np.eye(2), atol=1e-14)

    def test_reorthogonalization_refuses_dependent_or_nearly_dependent_vectors(self):
        class Vec:
            def __init__(self, vals):
                self.values = np.array(vals, dtype=float)
            def norm(self):
                return float(np.linalg.norm(self.values))
            def dot(self, other):
                return float(self.values @ other.values)
            def axpy(self, alpha, other):
                self.values += alpha * other.values
            def scale(self, alpha):
                self.values *= alpha

        for second in ([1., 0.], [1., 1e-12]):
            with self.subTest(second=second):
                basis = [Vec([1., 0.]), Vec(second)]
                with self.assertRaisesRegex(ValueError, 'linearly dependent'):
                    ENV['_orthonormalize_null_basis'](basis, 'right')

    def test_reorthogonalization_does_not_hide_non_kernel_direction(self):
        class Vec:
            def __init__(self, vals):
                self.values = np.array(vals, dtype=float)
            def norm(self):
                return float(np.linalg.norm(self.values))
            def dot(self, other):
                return float(self.values @ other.values)
            def axpy(self, coeff, other):
                self.values += coeff * other.values
            def scale(self, coeff):
                self.values *= coeff
            def destroy(self):
                pass

        class Matrix:
            def createVecLeft(self):
                return Vec([0., 0.])
            def createVecRight(self):
                return Vec([0., 0.])
            def mult(self, source, target):
                target.values[:] = np.array([[1., 0.], [0., 0.]]) @ source.values
            def multTranspose(self, source, target):
                self.mult(source, target)

        right = [Vec([1., 0.])]
        ENV['_orthonormalize_null_basis'](right, 'right')
        with self.assertRaisesRegex(ValueError, 'uncertified'):
            ENV['_certify_null_bases'](Matrix(), [], right, 1e-12)

    def test_index_layout_does_not_assume_contiguity(self):
        d,a=ENV['index_layout'](8,np.array([1,4,6]))
        np.testing.assert_array_equal(d,[0,2,3,5,7])
        np.testing.assert_array_equal(a,[1,4,6])

    def test_reject_duplicate_and_unordered_indices(self):
        for a in (np.array([3,3]),np.array([4,1]),np.array([-1,1]),np.array([1,8])):
            with self.subTest(a=a):
                with self.assertRaises(ValueError):
                    ENV['index_layout'](8,a)

    def test_invalid_cutoff_and_cap_rejected(self):
        from unittest.mock import patch
        with patch.dict(ENV['os'].environ,{'SCRIMP_DAE_RANK_NULLITY_CAP':'0'}):
            with self.assertRaises(ValueError):ENV['rank_options']()
        with patch.dict(ENV['os'].environ,{'SCRIMP_DAE_RANK_NULLITY_CAP':'2',
                                         'SCRIMP_DAE_RANK_RELATIVE_CUTOFF':'0.5'}):
            with self.assertRaises(ValueError):ENV['rank_options']()

    def test_reject_complex_coefficient(self):
        self.assertEqual(ENV['_real_scalar'](1+1e-14j,'test'),1.)
        with self.assertRaises(ValueError):
            ENV['_real_scalar'](1+2j,'test')


def native_smoke():
    """Independent tiny fully assembled PETSc matrices; all ranks participate."""
    from mpi4py import MPI
    from petsc4py import PETSc
    from scrimp.utils.rank_reduced_distributed import solve_native_distributed_reduced

    def create_dense_rows(array):
        n,m=array.shape
        matrix=PETSc.Mat().createAIJ(size=(n,m),nnz=m,comm=PETSc.COMM_WORLD)
        lo,hi=matrix.getOwnershipRange()
        for i in range(lo,hi):
            cols=np.flatnonzero(array[i])
            if cols.size:
                matrix.setValues([i],cols.astype(PETSc.IntType),array[i,cols])
        matrix.assemble()
        return matrix

    scenarios=[]
    # Index-2, two true algebraic null directions, with nonnormal Jaa.
    scenarios.append(('nullity2',2,np.diag([2.,3.,0.,0.,0.,0.]),
                      np.array([
                        [1.,0.,0.,0.,1.,0.],
                        [0.,1.,0.,0.,0.,1.],
                        [0.,0.,2.,.5,0.,0.],
                        [0.,0.,0.,3.,0.,0.],
                        [1.,0.,0.,0.,0.,0.],
                        [0.,1.,0.,0.,0.,0.],
                      ]), np.array([-.2,.4,0.,0.,0.,0.,0.,0.,0.2,-.3]),
                      np.array([2,3,4,5])))
    # Regular algebraic Jaa, nullity 0, same native initial KKT semantics.
    scenarios.append(('regular',0,np.diag([2.,3.,0.,0.,0.]),
                      np.array([
                        [1.,0.,0.,0.,1.],
                        [0.,1.,0.,0.,0.],
                        [0.,0.,2.,.5,0.],
                        [0.,0.,0.,3.,1.],
                        [1.,0.,0.,0.,4.],
                      ]),np.array([-.2,.4,0.,0.,0.,.1,-.2,.3]),
                      np.array([2,3,4])))
    # One hidden constraint; independent left/right null vectors.
    scenarios.append(('nullity1',1,np.diag([2.,3.,0.,0.,0.]),
                      np.array([
                        [1.,0.,0.,0.,1.],
                        [0.,1.,0.,0.,0.],
                        [0.,0.,1.,2.,0.],
                        [0.,0.,0.,1.,1.],
                        [1.,0.,0.,0.,0.],
                      ]),np.array([-.2,.4,0.,0.,0.,0.,0.,-.5]),
                      np.array([2,3,4])))
    for label,expected_k,m_dense,j_dense,b_dense,a in scenarios:
        n=m_dense.shape[0]
        na=len(a)
        mat=create_dense_rows(m_dense)
        jac=create_dense_rows(j_dense)
        # [ M  J[:,a] ; J[a,:] 0 ] as *native* distributed PETSc matrix.
        original=np.zeros((n+na,n+na))
        original[:n,:n]=m_dense
        original[:n,n:]=j_dense[:,a]
        original[n:,:n]=j_dense[a,:]
        augmented=create_dense_rows(original)
        b=augmented.createVecLeft()
        lo,hi=b.getOwnershipRange()
        for row in range(lo,hi):
            if b_dense[row]: b.setValue(row,b_dense[row])
        b.assemble()
        ans=None
        residue=augmented.createVecLeft()
        try:
            ans=solve_native_distributed_reduced(PETSc,mat,jac,a,b)
            augmented.mult(ans.vector,residue)
            residue.axpy(-1.,b)
            norm=float(residue.norm())
            assert norm<1e-9,(label,norm,ans.report)
            assert ans.report['nullity_jaa']==expected_k,(label,ans.report)
            assert ans.report['mpi_ranks']==MPI.COMM_WORLD.size
            assert ans.report['reduced_size']==n-na+expected_k
            assert not ans.report['mpi_qualified']
            if MPI.COMM_WORLD.rank==0:
                print(f'PASS_ISSUE43_DISTRIBUTED_SLEPC {label}: MPI={MPI.COMM_WORLD.size} '
                      f'nullity={expected_k} reduced={ans.report["reduced_size"]} '
                      f'original_KKT_residual={norm:.9e}',flush=True)
        finally:
            if ans is not None: ans.vector.destroy()
            residue.destroy();b.destroy();augmented.destroy();jac.destroy();mat.destroy()
    print('PASS_ISSUE43_DISTRIBUTED_NATIVE_SMOKE',MPI.COMM_WORLD.size,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native-smoke',action='store_true')
    args=parser.parse_args()
    if args.native_smoke:
        native_smoke()
    else:
        unittest.main(argv=[__file__],verbosity=2)
