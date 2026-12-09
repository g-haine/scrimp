# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Source-only regression for direct Hermitian EPS half-vector classification.

Real EPS eigenvectors of H(A) may be pure (w, 0) or (0, v).
Do not normalize a numerical-zero half into an artificial kernel direction.
"""
import ast
import unittest
from pathlib import Path

import numpy as np


SOURCE = (Path(__file__).resolve().parents[1]
          / "sandbox/probe_issue43_direct_eps_mpi.py")
TREE = ast.parse(SOURCE.read_text(encoding="utf-8"))
ENV = {"np": np}
for node in TREE.body:
    if (isinstance(node, ast.FunctionDef)
            and node.name == "_classify_cyclic_halves"):
        exec(compile(ast.Module(body=[node], type_ignores=[]),
                     str(SOURCE), "exec"), ENV)
CLASSIFY = ENV["_classify_cyclic_halves"]


class CyclicHalfProjectionRules(unittest.TestCase):
    def test_pure_right_kernel_mode(self):
        left, right, threshold = CLASSIFY(1., 1.80702825e-16, 1., 1e-14)
        self.assertFalse(left)
        self.assertTrue(right)
        self.assertGreater(threshold, 1.80702825e-16)

    def test_pure_left_kernel_mode(self):
        left, right, _ = CLASSIFY(1., 1., 0., 1e-14)
        self.assertTrue(left)
        self.assertFalse(right)

    def test_mixed_kernel_mode_keeps_both(self):
        left, right, _ = CLASSIFY(1., 0.6, 0.8, 1e-14)
        self.assertTrue(left)
        self.assertTrue(right)

    def test_below_residual_precision_is_discarded(self):
        left, right, threshold = CLASSIFY(1., 2e-10, 1., 1e-10)
        self.assertFalse(left)
        self.assertTrue(right)
        self.assertGreater(threshold, 2e-10)

    def test_distributed_scatters_use_matnest_global_block_is(self):
        """An MPI MatNest cannot be split by fixed global +n offsets."""
        names = {node.name: node for node in TREE.body
                 if isinstance(node, ast.FunctionDef)}
        extract = names["_extract_half"]
        parameters = [arg.arg for arg in extract.args.args]
        self.assertIn("block_is", parameters)
        self.assertNotIn("offset", parameters)
        extract_source = ast.get_source_segment(
            SOURCE.read_text(encoding="utf-8"), extract)
        self.assertIn("block_is.getIndices()", extract_source)
        run_source = ast.get_source_segment(
            SOURCE.read_text(encoding="utf-8"), names["run_case"])
        self.assertIn("nest.getNestISs()", run_source)
        self.assertIn("nest_column_iss[0]", run_source)
        self.assertIn("nest_column_iss[1]", run_source)
        self.assertIn("EPS zero eigenmodes are not orthogonal", run_source)

    def test_scatter_must_preserve_global_norm(self):
        with self.assertRaisesRegex(RuntimeError, "do not conserve EPS norm"):
            CLASSIFY(1., 0.2, 0.3, 1e-14)

    def test_never_accept_invalid_or_missing_halves(self):
        for args in (
            (1., 0., 0., 1e-14),
            (0., 0., 0., 0.),
            (1., np.nan, 1., 1e-14),
            (1., 1., -0.5, 1e-14),
            (1., np.inf, 1., 1e-14),
        ):
            with self.subTest(args=args), self.assertRaises(RuntimeError):
                CLASSIFY(*args)


if __name__ == "__main__":
    unittest.main(verbosity=2)
