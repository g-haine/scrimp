"""Independent, solver-free #43 rank-reduced DAE kernel tests."""
import importlib.util
import pathlib
import unittest
import numpy as np
from scipy import sparse

FILE=(pathlib.Path(__file__).resolve().parents[1]
      / 'scrimp/utils/rank_reduced_reference.py')
SPEC=importlib.util.spec_from_file_location('rank_reduced_reference',FILE)
MOD=importlib.util.module_from_spec(SPEC)
import sys
sys.modules[SPEC.name]=MOD
SPEC.loader.exec_module(MOD)


class RankReducedReferenceTests(unittest.TestCase):
    def test_two_hidden_constraints(self):
        # Two independent free reactions, two differentiated constraints.
        mass=sparse.diags([2.,3.,0.,0.],format='csr')
        jac=sparse.csr_matrix([
            [0.,0.,1.,0.], [0.,0.,0.,1.],
            [1.,0.,0.,0.], [0.,1.,0.,0.],
        ])
        b=np.array([1.,2.,0.,0.,.3,-.2])
        ref=MOD.solve_reduced_reference(mass,jac,np.array([2,3]),b)
        self.assertEqual(ref.report['rank_jaa'],0)
        self.assertEqual(ref.report['nullity_jaa'],2)
        self.assertEqual(ref.report['reduced_size'],4)
        np.testing.assert_allclose(ref.vector[:2],[.3,-.2],atol=1e-13)
        np.testing.assert_allclose(ref.vector[-2:],[.4,2.6],atol=1e-13)
        self.assertLess(ref.report['original_full_kkt_residual_l2'],1e-12)

    def test_nonnormal_distinct_left_right_nullspaces(self):
        mass=sparse.diags([2.,0.,0.],format='csr')
        jac=sparse.csr_matrix([
            [0.,1.,0.], [0.,1.,1.], [1.,0.,0.],
        ])
        # Jaa = [[1,1],[0,0]]; left null is e2 and right is (1,-1).
        b=np.array([2.,0.,0.,1.2,.7])
        ref=MOD.solve_reduced_reference(mass,jac,np.array([1,2]),b)
        self.assertEqual(ref.report['nullity_jaa'],1)
        np.testing.assert_allclose(ref.vector[0],.7,atol=1e-12)
        np.testing.assert_allclose(ref.vector[1:3],[.6,.6],atol=1e-12)
        self.assertLess(ref.report['original_full_kkt_residual_l2'],1e-12)
        # PETSc result reconstruction is independent of SciPy solve path.
        other=MOD.reconstruct_reduced_reference(
            mass,jac,np.array([1,2]),b,ref.reduced_solution)
        np.testing.assert_allclose(ref.vector,other.vector,atol=1e-12)

    def test_regular_index_one(self):
        mass=sparse.diags([3.,0.],format='csr')
        jac=sparse.csr_matrix([[0.,1.],[2.,4.]])
        ref=MOD.solve_reduced_reference(
            mass,jac,np.array([1]),np.array([6.,0.,5.]))
        self.assertEqual(ref.report['nullity_jaa'],0)
        self.assertEqual(ref.report['reduced_size'],1)
        self.assertLess(ref.report['original_full_kkt_residual_l2'],1e-12)

    def test_reject_inconsistent_projected_algebraic_rhs(self):
        mass=sparse.diags([1.,0.])
        jac=sparse.csr_matrix([[0.,1.],[1.,0.]])
        with self.assertRaisesRegex(ValueError,'not projected'):
            MOD.solve_reduced_reference(mass,jac,np.array([1]),
                                        np.array([0.,1.,0.]))

    def test_reject_non_semiexplicit_mass(self):
        mass=sparse.eye(2,format='csr')
        jac=sparse.eye(2,format='csr')
        with self.assertRaisesRegex(ValueError,'Non-semi-explicit'):
            MOD.solve_reduced_reference(mass,jac,np.array([1]),np.zeros(3))

    def test_reject_singular_reduced_kkt(self):
        mass=sparse.csr_matrix((2,2))
        jac=sparse.csr_matrix((2,2))
        with self.assertRaisesRegex(ValueError,'singular'):
            MOD.solve_reduced_reference(mass,jac,np.array([1]),np.zeros(3))

    def test_refuse_tiny_nonzero_near_rank_threshold(self):
        mass=sparse.diags([1.,0.,0.],format='csr')
        jac=sparse.diags([0.,1.,1e-10],format='csr')
        with self.assertRaisesRegex(ValueError,'Uncertain Jaa rank'):
            MOD.solve_reduced_reference(mass,jac,np.array([1,2]),np.zeros(5))

    def test_wrong_mumps_vector_rejected(self):
        mass=sparse.diags([2.,0.],format='csr')
        jac=sparse.csr_matrix([[0.,1.],[1.,0.]])
        ref=MOD.solve_reduced_reference(mass,jac,np.array([1]),np.array([1.,0.,0.]))
        with self.assertRaisesRegex(ValueError,'Original KKT not satisfied'):
            MOD.reconstruct_reduced_reference(
                mass,jac,np.array([1]),np.array([1.,0.,0.]),
                ref.reduced_solution+1.)

    def test_bounded_serial_memory(self):
        n=2049
        matrix=sparse.eye(n,format='csr')
        with self.assertRaisesRegex(ValueError,'limited to 2048'):
            MOD.solve_reduced_reference(
                matrix,matrix,np.array([n-1]),np.zeros(n+1))

    def test_refuse_mpi_without_gather(self):
        class MPI2:
            def getComm(self):return self
            def getSize(self):return 2
        with self.assertRaisesRegex(ValueError,'refuses MPI>1'):
            MOD.serial_petsc_csr(MPI2())


if __name__ == '__main__':
    unittest.main(verbosity=2)
