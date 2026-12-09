#!/usr/bin/env python3
"""Source-only regression gates for rank-zero output ownership.

Run: python tests/test_swe_moving_tank_mpi_outputs.py
No SCRIMP/GetFEM/PETSc/MPI launch needed; real MPI must be tested separately.
"""
import sys
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'sandbox'))
import swe_moving_tank_scrimp as tank


class FakeComm:
    def __init__(self, rank=0, remote=None, broadcast=None):
        self.rank, self.remote, self.broadcast = rank, remote, broadcast
    def Get_rank(self):
        return self.rank
    def Get_size(self):
        return 1 if self.remote is None else 2
    def bcast(self, value, root=0):
        assert root == 0
        return value if self.rank == 0 else self.broadcast
    def allgather(self, value):
        return [value] if self.remote is None else [value, self.remote]


class MPIOutputOwnershipTests(unittest.TestCase):
    def test_only_rank_zero_writes(self):
        calls = []
        tank.mpi_root_action(FakeComm(), 'write', lambda: calls.append('root'))
        self.assertEqual(calls, ['root'])
        self.assertIsNone(tank.mpi_root_action(
            FakeComm(rank=1), 'write',
            lambda: self.fail('nonroot attempted output write')))

    def test_root_failure_propagates(self):
        def fail():
            raise FileExistsError('native')
        with self.assertRaisesRegex(RuntimeError, 'rank 0: FileExistsError'):
            tank.mpi_root_action(FakeComm(), 'mkdir', fail)
        with self.assertRaisesRegex(RuntimeError, 'rank 0: FileExistsError'):
            tank.mpi_root_action(
                FakeComm(rank=1, broadcast='FileExistsError: native'),
                'mkdir', lambda: self.fail('nonroot action executed'))

    def test_collective_failures(self):
        with self.assertRaisesRegex(RuntimeError, 'rank 0: ValueError'):
            tank.mpi_collective_action(
                FakeComm(), 'compute',
                lambda: (_ for _ in ()).throw(ValueError('bad input')))
        with self.assertRaisesRegex(RuntimeError, 'rank 1: failure'):
            tank.mpi_collective_action(
                FakeComm(remote='failure'), 'compute', lambda: 'ok')

    def test_global_trajectory_digest(self):
        t = np.array([0., .1, .2])
        z = [np.array([2., 3., 4.]),
             np.array([2.1, 3.1, 4.1]),
             np.array([2.2, 3.2, 4.2])]
        saved_t, saved_z = tank.certify_mpi_native_states(FakeComm(), t, z, 3)
        self.assertTrue(np.array_equal(saved_t, t))
        self.assertEqual(len(saved_z), 3)
        with self.assertRaisesRegex(RuntimeError, 'full consistent global FE'):
            tank.certify_mpi_native_states(FakeComm(), t, z, 4)
        with self.assertRaisesRegex(RuntimeError, 'ranks disagree'):
            tank.certify_mpi_native_states(
                FakeComm(remote=(3, 3, '0'*64)), t, z, 3)

    def test_invalid_times_and_nonfinite_data(self):
        z = [np.array([1., 2.]), np.array([2., 3.])]
        with self.assertRaisesRegex(RuntimeError, 'shape/finite'):
            tank.certify_mpi_native_states(FakeComm(), [.2, .1], z, 2)
        with self.assertRaisesRegex(RuntimeError, 'shape/finite'):
            tank.certify_mpi_native_states(
                FakeComm(), [0., .1],
                [z[0], np.array([float('nan'), 2.])], 2)


if __name__ == '__main__':
    unittest.main(verbosity=2)
