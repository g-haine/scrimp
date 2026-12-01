# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Model-independent index-reduction math tests; no PETSc/GetFEM imports."""

import ast
from pathlib import Path
import unittest
import numpy as np

SOURCE=Path(__file__).resolve().parents[1]/"scrimp/utils/index_reduced_dae.py"
TREE=ast.parse(SOURCE.read_text())
ENV={"np":np,"UnsupportedIndexReducedDAE":type("UnsupportedIndexReducedDAE",(ValueError,),{}),
     "InconsistentDAEInitialData":type("InconsistentDAEInitialData",(RuntimeError,),{})}
for name in ("_nullspaces","_rank_reduced_step"):
    node=next(x for x in TREE.body if isinstance(x,ast.FunctionDef) and x.name==name)
    exec(compile(ast.Module(body=[node],type_ignores=[]),str(SOURCE),"exec"),ENV)


class GenericDAEReductionMath(unittest.TestCase):
    def test_one_hidden_constraint_determines_reaction(self):
        M=np.diag([2.,3.])
        fd=np.array([-2.,6.])
        JA=np.array([[1.,1.]])
        Jd=np.array([[1.],[-1.]])
        W=np.ones((1,1))
        V=np.ones((1,1))
        x,eta,error=ENV["_rank_reduced_step"](
            M,fd,JA,Jd,W,V,np.zeros(1)
        )
        self.assertLess(error,1e-12)
        np.testing.assert_allclose(M@x+Jd@eta+fd,0,atol=1e-13)
        np.testing.assert_allclose(JA@x,0,atol=1e-13)

    def test_regular_index_one_case(self):
        x,eta,error=ENV["_rank_reduced_step"](
            np.diag([2.,4.]),np.array([2.,-8.]),
            np.zeros((0,2)),np.zeros((2,0)),
            np.zeros((0,0)),np.zeros((0,0)),np.zeros(0),
        )
        np.testing.assert_allclose(x,[-1.,2.])
        self.assertEqual(len(eta),0)
        self.assertLess(error,1e-13)

    def test_rank_revealing_nullspaces(self):
        J=np.array([[3.,0.,0.],[0.,2.,0.],[0.,0.,0.]])
        rank,W,V,_=ENV["_nullspaces"](J)
        self.assertEqual(rank,2)
        self.assertEqual(W.shape,(3,1))
        np.testing.assert_allclose(W.T@J,0,atol=1e-13)
        np.testing.assert_allclose(J@V,0,atol=1e-13)

    def test_singular_acceleration_kkt_rejected(self):
        with self.assertRaisesRegex(ValueError,"singular"):
            ENV["_rank_reduced_step"](
                np.zeros((2,2)),np.ones(2),
                np.zeros((1,2)),np.zeros((2,1)),
                np.ones((1,1)),np.ones((1,1)),np.zeros(1),
            )


if __name__=="__main__":
    unittest.main()
