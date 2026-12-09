# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Offline source guards for the opt-in Hermitian EPS spectral engine.

Native PETSc/SLEPc MPI qualification is a separate required gate:
 SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps \\
 SCRIMP_DAE_RANK_EPS_SHIFT=0.1 \\
 mpiexec -n 1|2|4 python tests/test_rank_reduced_distributed.py --native-smoke
"""
import ast
import os
import unittest
from unittest import mock

import numpy as np
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EPS = ROOT / "scrimp/utils/rank_reduced_hermitian_eps.py"
BACKEND = ROOT / "scrimp/utils/rank_reduced_distributed.py"
BRIDGE = ROOT / "scrimp/utils/sparse_index_reduced_dae.py"
TEXT = EPS.read_text(encoding="utf-8")
TREE = ast.parse(TEXT)
NODES = {node.name: node for node in TREE.body
         if isinstance(node, ast.FunctionDef)}

env = {}
exec(compile(ast.Module(body=[NODES["_eps_requested_sizes"]],
                       type_ignores=[]), str(EPS), "exec"), env)
REQUESTS = env["_eps_requested_sizes"]
EPS_TOL_ENV = {"np": np, "os": os}
exec(compile(ast.Module(body=[NODES["eps_tolerance_option"]],
                       type_ignores=[]), str(EPS), "exec"), EPS_TOL_ENV)
EPS_TOL = EPS_TOL_ENV["eps_tolerance_option"]


class HermitianEPSRules(unittest.TestCase):
    def test_spectral_search_is_bounded_and_increases(self):
        self.assertEqual(REQUESTS(100, 8), [6, 10, 18])
        self.assertEqual(REQUESTS(4, 2), [6])
        self.assertEqual(REQUESTS(3, 8), [5])
        for n in (1, 2, 3, 4, 16, 100):
            for cap in (1, 2, 8, 32):
                requests = REQUESTS(n, cap)
                self.assertGreaterEqual(len(requests), 1)
                self.assertEqual(requests, sorted(set(requests)))
                self.assertLessEqual(max(requests), min(max(1, 2*n-1), 2*cap+2))

    def test_explicit_eps_iteration_tolerance_controls_actual_solver(self):
        with mock.patch.dict(os.environ, {}, clear=True):
            self.assertEqual(EPS_TOL(), 1e-12)
        with mock.patch.dict(os.environ,
                             {"SCRIMP_DAE_RANK_EPS_TOL": "1e-14"}):
            self.assertEqual(EPS_TOL(), 1e-14)
        for invalid in ("0", "-1e-14", "nan", "inf", "1e-17",
                        "1e-9", "not-a-number"):
            with self.subTest(value=invalid):
                with mock.patch.dict(os.environ,
                                     {"SCRIMP_DAE_RANK_EPS_TOL": invalid}):
                    with self.assertRaises(ValueError):
                        EPS_TOL()
        solver = ast.get_source_segment(
            TEXT, NODES["direct_eps_nullspaces"])
        self.assertIn("requested_tol = eps_tolerance_option()", solver)
        self.assertIn("eps.setTolerances(tol=requested_tol", solver)
        self.assertIn("effective_tol, effective_max_it = eps.getTolerances()", solver)
        self.assertIn("np.isclose(effective_tol, requested_tol", solver)
        self.assertIn('"effective_tol": float(effective_tol)', solver)

    def test_requires_explicit_shift_and_checks_observed_gap(self):
        func = ast.get_source_segment(TEXT, NODES["eps_shift_option"])
        self.assertIn("SCRIMP_DAE_RANK_EPS_SHIFT", func)
        self.assertIn("10. * threshold", func)
        solver = ast.get_source_segment(TEXT, NODES["direct_eps_nullspaces"])
        self.assertIn("gap > 2. * shift", solver)
        self.assertIn("gap_positive > 2. * shift", solver)
        self.assertIn("num_zero % 2 == 0", solver)
        self.assertIn("num_zero // 2", solver)
        self.assertIn("_certify_null_bases", solver)
        self.assertIn("defect > threshold / 10.", solver)
        self.assertIn("_check_certificate(absolute", solver)

    def test_uses_actual_nested_block_indices_and_native_operator(self):
        extract = ast.get_source_segment(TEXT, NODES["_scatter_block"])
        self.assertIn("column_is.getIndices()", extract)
        self.assertIn("PETSc.Scatter()", extract)
        self.assertNotIn("indices + offset", extract)
        solver = ast.get_source_segment(TEXT, NODES["direct_eps_nullspaces"])
        self.assertIn("nest.getNestISs()", solver)
        self.assertIn("hermitian.mult(x, hx)", solver)
        self.assertIn("matrix, w, v", solver)
        self.assertIn("_projected_halves_are_significant", solver)

    def test_null_polishing_is_opt_in_and_reuses_original_bordered_lu(self):
        backend = BACKEND.read_text(encoding="utf-8")
        border = (ROOT / "scrimp/utils/rank_reduced_algebraic_bordered.py"
                  ).read_text(encoding="utf-8")
        self.assertIn('SCRIMP_DAE_RANK_NULL_POLISH","0"', backend)
        self.assertIn('null_polish not in ("0","1")', backend)
        self.assertIn('if pre <= 1e-12:', backend)
        self.assertIn('polish_bordered_null_bases(', backend)
        self.assertIn('null_defects=_certify_null_bases(aa,w,v,1e-11)', backend)
        self.assertIn("def assemble_bordered_operator(", border)
        self.assertIn("def factor_bordered_operator(", border)
        self.assertIn("def polish_bordered_null_bases(", border)
        self.assertIn("solver.solveTranspose(rhs, sol)", border)
        self.assertIn("def reconstruct_bordered_algebraic_rate(", border)
        self.assertIn("matrix = assemble_bordered_operator(aa, w, v, keep)",
                      border)

    def test_eps_is_opt_in_and_old_svd_remains_default(self):
        source = BACKEND.read_text(encoding="utf-8")
        self.assertIn('SCRIMP_DAE_RANK_SPECTRAL_ENGINE", "svd"', source)
        self.assertIn('if spectral_engine == "eps":', source)
        self.assertIn("direct_eps_nullspaces(", source)
        self.assertIn("_small_singular_vectors(SLEPc,aa", source)
        self.assertIn("'mpi_qualified':False", source)
        bridge = BRIDGE.read_text(encoding="utf-8")
        self.assertIn('solver_type = reduced.report["backend"]', bridge)


if __name__ == "__main__":
    unittest.main(verbosity=2)
