# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Offline regression for full FE-state parity of issue #43 physical MPI runs."""
import ast
import unittest
from pathlib import Path

import numpy as np


SOURCE = (Path(__file__).resolve().parents[1]
          / "sandbox/probe_issue43_physical_mpi.py")
text = SOURCE.read_text(encoding="utf-8")
tree = ast.parse(text)
env = {"np": np}
for node in tree.body:
    if (isinstance(node, ast.FunctionDef)
            and node.name == "check_accepted_state_parity"):
        exec(compile(ast.Module(body=[node], type_ignores=[]),
                     str(SOURCE), "exec"), env)
CHECK = env["check_accepted_state_parity"]


class PhysicalMPIStateParity(unittest.TestCase):
    def setUp(self):
        self.t = np.array([0., .0005, .001, .0015, .002])
        self.z = np.array([[0., 1., 5.], [1., 2., 6.],
                           [2., 3., 7.], [3., 4., 8.], [4., 5., 9.]])

    def test_identical_fe_states_pass(self):
        report = CHECK(self.t, self.z, self.t, self.z)
        self.assertEqual(report["max_abs_dof_difference"], 0.)
        self.assertEqual(report["dofs"], 3)
        self.assertEqual(report["states"], 5)

    def test_roundoff_perturbation_passes(self):
        result = self.z.copy()
        result[3, 0] += 5e-11
        self.assertLess(CHECK(self.t, result, self.t, self.z)
                        ["max_abs_dof_difference"], 1e-10)

    def test_single_dof_drift_fails(self):
        result = self.z.copy()
        result[3, 0] += 1e-5
        with self.assertRaisesRegex(RuntimeError, "dof_index=0"):
            CHECK(self.t, result, self.t, self.z)

    def test_time_grid_mismatch_fails(self):
        shifted = self.t.copy()
        shifted[-1] += 1e-7
        with self.assertRaisesRegex(RuntimeError, "time grids differ"):
            CHECK(shifted, self.z, self.t, self.z)

    def test_truncated_dofs_fail(self):
        with self.assertRaisesRegex(RuntimeError, "shape/time/finite invalid"):
            CHECK(self.t, self.z[:, :-1], self.t, self.z)

    def test_nonfinite_and_nonmonotonic_fail(self):
        changed = self.z.copy()
        changed[2, 1] = np.nan
        with self.assertRaisesRegex(RuntimeError, "shape/time/finite invalid"):
            CHECK(self.t, changed, self.t, self.z)
        times = self.t.copy()
        times[3] = times[2]
        with self.assertRaisesRegex(RuntimeError, "shape/time/finite invalid"):
            CHECK(times, self.z, self.t, self.z)


if __name__ == "__main__":
    unittest.main(verbosity=2)
