# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Dependency-light regression for h*dt(p) versus dt(h*p)."""

import importlib.util
from pathlib import Path
import unittest

import numpy as np


ROOT = Path(__file__).resolve().parents[1]


def load_module(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


partial = load_module("partial_mass_tested", "scrimp/utils/partial_mass.py")
Brick = load_module("brick_tested", "scrimp/brick.py").Brick


class MockModel:
    def interval_of_variable(self, name):
        return {"h": (0, 1), "p": (1, 1)}[name]


class MockVec:
    def __init__(self, values):
        self.values = np.array(values, dtype=float)

    def copy(self):
        return MockVec(self.values.copy())

    def getOwnershipRange(self):
        return (0, len(self.values))

    def getArray(self):
        return self.values

    def destroy(self):
        pass


class MockMat:
    def __init__(self, dense):
        self.dense = np.asarray(dense, dtype=float).copy()

    def getValuesCSR(self):
        row, col = np.nonzero(self.dense)
        ptr = np.zeros(self.dense.shape[0] + 1, dtype=int)
        for r in row:
            ptr[r + 1] += 1
        return np.cumsum(ptr), col, self.dense[row, col]

    def getOwnershipRange(self):
        return 0, self.dense.shape[0]

    def getSize(self):
        return self.dense.shape

    def setValues(self, row, cols, values):
        self.dense[int(np.asarray(row).ravel()[0]), np.asarray(cols, dtype=int)] = values

    def assemble(self):
        pass


class CSRMat(MockMat):
    """Simulate petsc4py's batched CSR insertion with owned row pointers."""
    def __init__(self, dense):
        super().__init__(dense)
        self.batch_calls = 0

    def setValuesCSR(self, pointers, columns, values):
        self.batch_calls += 1
        for row in range(self.dense.shape[0]):
            begin, end = int(pointers[row]), int(pointers[row+1])
            self.dense[row, columns[begin:end]] = values[begin:end]


class PartialMassTests(unittest.TestCase):
    def test_explicit_contract(self):
        brick = Brick(
            "M_p", "h*p.Test_p", [1], dt=True,
            linear=False, position="flow", dt_variables=("p",),
        )
        self.assertEqual(brick.get_dt_variables(), ("p",))
        self.assertIsNone(Brick(
            "old", "h*p.Test_p", [1], dt=True,
            linear=False, position="flow",
        ).get_dt_variables())

    def test_reject_ambiguous_specification(self):
        for value in ("p", (), ("p", "p"), ("invalid-name",)):
            with self.subTest(value=value), self.assertRaises((ValueError, TypeError)):
                Brick(
                    "bad", "h*p.Test_p", [1], dt=True, linear=False,
                    position="flow", dt_variables=value,
                )
        with self.assertRaises(ValueError):
            Brick("bad", "h*p.Test_p", [1], dt=True,
                  linear=True, position="flow", dt_variables=("p",))

    def test_selective_h_dot_no_momentum_impulse(self):
        # GetFEM tangent of Q=hp, in the (h,p) variables.
        h, p = 2., 3.
        raw = np.array([[p, h]])
        mat = MockMat(raw)
        mask = partial.time_column_mask(MockModel(), ("p",), 2)
        partial.retain_time_columns(mat, mask)
        np.testing.assert_array_equal(mat.dense, [[0., h]])
        self.assertEqual((mat.dense @ np.array([4., 0.])).item(), 0.)
        self.assertEqual((mat.dense @ np.array([0., 5.])).item(), 10.)
        self.assertEqual((raw @ np.array([4., 0.])).item(), 12.)

    def test_hessian_uses_full_columns_but_masked_direction(self):
        # M(h,p)*zd=h*pdot. Therefore d_z(M*zd)=[pdot, 0],
        # whereas dt(hp) would instead produce [pdot, hdot].
        z = np.array([2., 3.])
        zd = np.array([.7, .4])
        mask = partial.time_column_mask(MockModel(), ("p",), 2)
        selected = partial.project_time_direction(MockVec(zd), mask).values
        np.testing.assert_array_equal(selected, [0., .4])

        def raw_tangent(state):
            h, p = state
            return np.array([[p, h]])

        eps = 1e-5
        hessian = (
            raw_tangent(z + eps * selected) -
            raw_tangent(z - eps * selected)
        ) / (2 * eps)
        np.testing.assert_allclose(hessian, [[.4, 0.]], atol=1e-11)
        # Reapplying column selection to the Hessian is WRONG:
        # it would remove the necessary derivative w.r.t. height.
        self.assertGreater(abs(hessian[0, 0]), .39)

    def test_mixed_bricks_use_independent_projectors_and_full_hessian(self):
        # Two nonlinear primitives Q1=hp and Q2=h*h*p select distinct
        # time states; projection must be applied BEFORE summing.
        h, p = 2., 3.
        raw1 = MockMat([[p, h], [0., 0.]])
        raw2 = MockMat([[0., 0.], [2*h*p, h*h]])
        partial.retain_time_columns(
            raw1, partial.time_column_mask(MockModel(), ('p',), 2))
        partial.retain_time_columns(
            raw2, partial.time_column_mask(MockModel(), ('h',), 2))
        total = raw1.dense + raw2.dense
        np.testing.assert_array_equal(total, [[0., h], [2*h*p, 0.]])
        zd = np.array([.7, .4])
        np.testing.assert_allclose(total @ zd, [h*zd[1], 2*h*p*zd[0]])

        def mass_action(state):
            height, momentum = state
            return np.array([height*zd[1], 2*height*momentum*zd[0]])

        direction = np.array([.031, -.023])
        eps = 1e-6
        actual = (
            mass_action(np.array([h,p])+eps*direction)
            - mass_action(np.array([h,p])-eps*direction)
        )/(2*eps)
        # Hessian output columns for h and p are NOT selected away.
        jac = np.array([[zd[1], 0.], [2*p*zd[0], 2*h*zd[0]]])
        np.testing.assert_allclose(actual, jac @ direction, atol=1e-9)

    def test_native_like_csr_batch_matches_legacy_and_writes_once(self):
        base = np.array([
            [1., 2., 0., 4.],
            [5., 0., 6., 7.],
            [0., 8., 9., 0.],
        ])
        mask = np.array([False, True, False, True])
        legacy, batch = MockMat(base), CSRMat(base)
        partial.retain_time_columns(legacy, mask)
        partial.retain_time_columns(batch, mask)
        np.testing.assert_array_equal(batch.dense, legacy.dense)
        np.testing.assert_array_equal(
            batch.dense, [[0.,2.,0.,4.], [0.,0.,0.,7.],
                          [0.,8.,0.,0.]],
        )
        self.assertEqual(batch.batch_calls, 1)

    def test_selects_independent_fe_intervals(self):
        self.assertEqual(
            partial.time_column_mask(MockModel(), ("h",), 2).tolist(),
            [True, False],
        )
        self.assertEqual(
            partial.time_column_mask(MockModel(), ("p",), 2).tolist(),
            [False, True],
        )


if __name__ == "__main__":
    unittest.main()
