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
                                                          '_certify_null_bases',
                                                          '_realify_null_basis',
                                                          '_certify_real_nullspaces'):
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

    def test_nonpositive_slepc_reason_reports_converged_triplets(self):
        """Physical MPI=1 reported 14 converged triplets with nsv=9."""
        class FakeVec:
            def destroy(self):
                pass

        class FakeOperator:
            def getComm(self):
                return 'fake_comm'
            def createVecLeft(self):
                return FakeVec()
            def createVecRight(self):
                return FakeVec()

        class FailedSVD:
            class Type:
                CYCLIC = 'cyclic'
            class Which:
                SMALLEST = 'smallest'
            def create(self, comm):
                return self
            def setOperator(self, op):
                pass
            def setOptionsPrefix(self, prefix):
                pass
            def setType(self, typ):
                pass
            def setWhichSingularTriplets(self, which):
                pass
            def setDimensions(self, *, nsv):
                self.nsv = nsv
            def setTolerances(self, **kwargs):
                pass
            def setFromOptions(self):
                pass
            def solve(self):
                pass
            def getConvergedReason(self):
                return -1
            def getConverged(self):
                return 14
            def getIterationNumber(self):
                return 3000
            def getSingularTriplet(self, i, left, right):
                return 0. if i < 13 else 2.
            def destroy(self):
                pass

        class FakeSLEPc:
            SVD = FailedSVD

        with self.assertRaisesRegex(ValueError,
                                    'reason=-1, iterations=3000, converged=14, requested=9') as caught:
            ENV['_small_singular_vectors'](
                FakeSLEPc, FakeOperator(), 9, 'scrimp_dae_rank_right_', [])
        self.assertIn('available_sigmas=', str(caught.exception))
        self.assertIn(' 2.]', str(caught.exception))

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

    def test_complex_cyclic_phase_realification_recovers_independent_real_kernels(self):
        """Physical operator is real, while complex SLEPc bases need not be."""
        class Vec:
            def __init__(self, vals):
                self.values = np.array(vals, dtype=np.complex128)
            def norm(self):
                return float(np.linalg.norm(self.values))
            def dot(self, other):
                # PETSc's VecDot(x,y) conjugates SECOND argument.
                return np.dot(self.values, np.conjugate(other.values))
            def copy(self):
                return Vec(self.values.copy())
            def getArray(self, readonly=False):
                return self.values
            def scale(self, alpha):
                self.values *= alpha
            def axpy(self, coeff, other):
                self.values += coeff * other.values
            def destroy(self):
                pass
        class Matrix:
            def __init__(self, values):
                self.values = np.array(values, dtype=float)
            def createVecLeft(self):
                return Vec(np.zeros(self.values.shape[0]))
            def createVecRight(self):
                return Vec(np.zeros(self.values.shape[1]))
            def mult(self, x, y):
                y.values[:] = self.values @ x.values
            def multTranspose(self, x, y):
                y.values[:] = self.values.T @ x.values
        J=Matrix(np.diag([2., 3., 0., 0.]))
        # Two complex-phase mixed eigenvectors in the true nullspace.
        e2=np.array([0.,0.,1.,0.]);e3=np.array([0.,0.,0.,1.])
        z0=Vec(np.exp(1j*.91)*(e2+1j*e3)/np.sqrt(2.))
        z1=Vec(np.exp(1j*.3)*(e2+.4*e3)/np.sqrt(1.16))
        self.assertGreater(abs(complex(z0.dot(z1)).imag), .1)
        keep=[]
        v,report=ENV['_realify_null_basis']([z0,z1], 'right', keep)
        self.assertEqual(len(v),2)
        self.assertEqual(report['real_nullity'],2)
        np.testing.assert_allclose(
            np.stack([x.values.imag for x in v]), np.zeros((2,4)), atol=1e-14)
        self.assertLess(max(ENV['_certify_null_bases'](J, [], v, 1e-12)),1e-12)
        gram=np.array([[a.dot(b) for b in v] for a in v])
        np.testing.assert_allclose(gram,np.eye(2),atol=1e-14)

    def test_realification_compresses_cyclic_duplicates_and_refuses_excess_modes(self):
        class Vec:
            def __init__(self, vals):
                self.values=np.array(vals,dtype=np.complex128)
            def norm(self):
                return float(np.linalg.norm(self.values))
            def dot(self, other):
                return np.dot(self.values, np.conjugate(other.values))
            def copy(self):
                return Vec(self.values.copy())
            def getArray(self, readonly=False):
                return self.values
            def axpy(self,c,o):
                self.values+=c*o.values
            def scale(self,c):
                self.values*=c
        # CYCLIC can return duplicate zero directions; Gram rank reveals
        # one real direction instead of blindly counting both triplets.
        v=Vec([1j,0.,0.])
        basis,diag=ENV['_realify_null_basis']([v,v.copy()],'right',[])
        self.assertEqual(len(basis), 1)
        self.assertEqual(diag['cyclic_zero_triplets_overcount'], 1)
        # One raw zero mode cannot supply two independent real modes:
        # that is a spectral/subspace inconsistency and must be rejected.
        v=Vec([1.,1j,0.])
        with self.assertRaisesRegex(ValueError, 'dimension 2 incompatible'):
            ENV['_realify_null_basis']([v],'right',[])

    def test_asymmetric_cyclic_raw_counts_certify_equal_real_nullspaces(self):
        """Regression: MPI=4 reported left 2 / right 3 zero triplets."""
        class Vec:
            def __init__(self, values):
                self.values = np.array(values, dtype=np.complex128)
            def norm(self):
                return float(np.linalg.norm(self.values))
            def dot(self, other):
                return np.dot(self.values, np.conjugate(other.values))
            def copy(self):
                return Vec(self.values.copy())
            def getArray(self, readonly=False):
                return self.values
            def scale(self, factor):
                self.values *= factor
            def axpy(self, factor, other):
                self.values += factor * other.values
            def destroy(self):
                pass

        class Matrix:
            def __init__(self):
                self.values = np.diag([2., 3., 0., 0.])
            def createVecLeft(self):
                return Vec([0., 0., 0., 0.])
            def createVecRight(self):
                return Vec([0., 0., 0., 0.])
            def mult(self, x, y):
                y.values[:] = self.values @ x.values
            def multTranspose(self, x, y):
                y.values[:] = self.values.T @ x.values

        e2 = Vec([0., 0., 1., 0.])
        e3 = Vec([0., 0., 0., 1.])
        # Two independent zero modes on the left, three raw on the
        # right, but the third right mode is a CYCLIC duplicate.
        left = [e2.copy(), e3.copy(), Vec([1., 0., 0., 0.])]
        right = [e2.copy(), e3.copy(), Vec([0., 0., 1., 1.]),
                 Vec([1., 0., 0., 0.])]
        w,v,l_diag,r_diag,defects = ENV['_certify_real_nullspaces'](
            Matrix(), [0., 0., 0., 2.], [0., 0., 2.],
            right, left, np.sqrt(13.), 1e-10, 8, [])
        self.assertEqual(len(w), 2)
        self.assertEqual(len(v), 2)
        self.assertEqual(l_diag['raw_cyclic_zero_triplets'], 2)
        self.assertEqual(r_diag['raw_cyclic_zero_triplets'], 3)
        self.assertEqual(r_diag['cyclic_zero_triplets_overcount'], 1)
        self.assertLess(max(defects), 1e-12)

        # A true independent left/right rank mismatch must still fail.
        with self.assertRaisesRegex(ValueError,
                                    'Independent real left/right kernel dimensions differ'):
            ENV['_certify_real_nullspaces'](
                Matrix(), [0., 0., 2.], [0., 2.],
                [e2.copy(), e3.copy(), Vec([1., 0., 0., 0.])],
                [e2.copy(), Vec([1., 0., 0., 0.])],
                np.sqrt(13.), 1e-10, 8, [])


    def test_native_mpi1_reported_three_cyclic_modes_have_real_nullity_two(self):
        """Reproduce observed MPI=1 Gram numbers: 3 modes span 2D only."""
        class Vec:
            def __init__(self, x):
                self.values=np.asarray(x,dtype=np.complex128)
            def norm(self):
                return float(np.linalg.norm(self.values))
            def dot(self,other):
                return np.dot(self.values,np.conjugate(other.values))
            def copy(self):
                return Vec(self.values.copy())
            def getArray(self,readonly=False):
                return self.values
            def scale(self,a):
                self.values*=a
            def axpy(self,a,other):
                self.values+=a*other.values
        # Three observed left basis directions lie in span(e2,e3),
        # no matter what SLEPc claims about the 3 near-zero triplets.
        raw=[
            Vec([0,0,-.251738974,-.179900448]),
            Vec([0,0,-.998635732,-.0522175761]),
            Vec([0,0,-.0522175761,.998635732]),
        ]
        for label, candidate in (
                ('left', raw),
                ('right', [
                    Vec([0,0,.357195905,-.402578582]),
                    Vec([0,0,.724365622,-.689416017]),
                    Vec([0,0,-.689416017,-.724365622]),
                ])):
            with self.subTest(side=label):
                vectors,diag=ENV['_realify_null_basis'](candidate,label,[])
                self.assertEqual(diag['real_nullity'],2)
                self.assertEqual(diag['cyclic_zero_triplets_overcount'],1)
                G=np.array([[a.dot(b) for b in vectors] for a in vectors])
                np.testing.assert_allclose(G,np.eye(2),atol=1e-12)
                self.assertEqual(len(vectors),2)

    def test_realification_uses_petsc_hermitian_dot_direction(self):
        """Vector.dot(previous) is the correct PETSc projection ordering."""
        class Vec:
            def __init__(self, vals):
                self.values=np.array(vals,dtype=np.complex128)
            def norm(self):
                return float(np.linalg.norm(self.values))
            def dot(self,other):
                return np.dot(self.values,np.conjugate(other.values))
            def copy(self):
                return Vec(self.values.copy())
            def getArray(self,readonly=False):
                return self.values
            def axpy(self,c,o):
                self.values+=c*o.values
            def scale(self,c):
                self.values*=c
        z=Vec([1.+2j,3.-4j]);p=Vec([1.-1j,2.+0j])
        # PETSc's two dot orders are complex conjugates.
        self.assertAlmostEqual(z.dot(p),np.conjugate(p.dot(z)))
        c=z.dot(p)/p.dot(p)
        z.axpy(-c,p)
        self.assertAlmostEqual(abs(z.dot(p)),0.,places=12)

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
                engine=ans.report.get('spectral_engine','svd')
                if engine not in ('svd','eps'):
                    raise AssertionError(f'Unexpected spectral engine {engine}')
                print(f'PASS_ISSUE43_DISTRIBUTED_{engine.upper()} '
                      f'{label}: MPI={MPI.COMM_WORLD.size} '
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
