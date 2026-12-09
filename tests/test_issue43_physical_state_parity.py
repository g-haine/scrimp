# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Offline regression for full FE-state parity of issue #43 physical MPI runs."""
import ast
import tempfile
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


DRIVER = (Path(__file__).resolve().parents[1]
          / "sandbox/swe_moving_tank_scrimp.py")
driver_text = DRIVER.read_text(encoding="utf-8")
driver_tree = ast.parse(driver_text)
save_env = {"np": np, "Path": Path}
for node in driver_tree.body:
    if (isinstance(node, ast.FunctionDef)
            and node.name == "save_native_states"):
        exec(compile(ast.Module(body=[node], type_ignores=[]),
                     str(DRIVER), "exec"), save_env)
SAVE = save_env["save_native_states"]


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



class NativeStateArchiveReuse(unittest.TestCase):
    def setUp(self):
        self.times = np.array([0., .0005, .001], dtype=float)
        self.states = np.array([[1., 2.], [1.5, 2.], [2., 2.]], dtype=float)

    def test_driver_writer_has_original_native_state_schema(self):
        with tempfile.TemporaryDirectory() as d:
            output = Path(d) / "native_states.npz"
            self.assertEqual(SAVE(output, self.times, self.states), output)
            with np.load(output, allow_pickle=False) as archive:
                self.assertEqual(set(archive.files), {"time", "z"})
                np.testing.assert_array_equal(archive["time"], self.times)
                np.testing.assert_array_equal(archive["z"], self.states)

    def test_driver_writer_accepts_original_state_list(self):
        with tempfile.TemporaryDirectory() as d:
            output = Path(d) / "native_states.npz"
            SAVE(output, self.times, [s.copy() for s in self.states])
            with np.load(output, allow_pickle=False) as archive:
                np.testing.assert_array_equal(archive["z"], self.states)

    def test_driver_writer_refuses_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            output = Path(d) / "native_states.npz"
            SAVE(output, self.times, self.states)
            with self.assertRaises(FileExistsError):
                SAVE(output, self.times, self.states)

    def test_driver_writer_rejects_bad_trajectories(self):
        with tempfile.TemporaryDirectory() as d:
            output = Path(d) / "native_states.npz"
            invalid = (
                (self.times, self.states[:-1]),
                (self.times[::-1], self.states),
                (self.times, np.full_like(self.states, np.nan)),
            )
            for t, z in invalid:
                with self.subTest(t=t, z=z):
                    with self.assertRaises(ValueError):
                        SAVE(output, t, z)
            self.assertFalse(output.exists())

    def test_probe_reuses_existing_driver_writer(self):
        self.assertIn('save_native_states(root/"native_states.npz"', text)
        self.assertNotIn("np.savez_compressed(", text)
        self.assertIn("save_native_states(folder/'native_states.npz'", driver_text)

class PhysicalMPIViscosityProbeReuse(unittest.TestCase):
    def test_existing_mpi_probe_selects_direct_or_resistive_port_without_new_driver(self):
        main = next(
            n for n in tree.body
            if isinstance(n, ast.FunctionDef) and n.name == "main")
        source = ast.get_source_segment(text, main)
        self.assertIn('choices=("direct", "resistive_port", "pfem")', source)
        self.assertIn('canonical_viscosity_form(args.viscosity_form)', source)
        self.assertIn('args.viscosity_form == "resistive_port"', source)
        self.assertIn('cfg = Physics(nu=args.nu)', source)
        self.assertIn('viscosity_form=args.viscosity_form', source)
        self.assertIn('states.shape != (t.size, dofs)', source)
        self.assertIn('reduced.get("reduced_size") == differential_dofs + expected_nullity',
                      source)
        self.assertIn('nullspace_polishing", {}).get("enabled") is True',
                      source)
        self.assertIn('parity = check_accepted_state_parity(', source)
        self.assertIn('save_native_states(root/"native_states.npz"', source)
        self.assertNotIn('dofs=658 algebraic=332', source)
        self.assertNotIn('PFEM viscosity test', source)

    def test_resistive_port_full_coefficient_width_is_supported(self):
        times = np.arange(21,dtype=float)*.002
        coefficients = np.arange(21*258, dtype=float).reshape((21,258))
        report = CHECK(times,coefficients,times,coefficients.copy())
        self.assertEqual(report["dofs"],258)
        self.assertEqual(report["states"],21)
        self.assertEqual(report["max_abs_dof_difference"],0.)
        different=coefficients.copy()
        different[10,257]+=1.
        with self.assertRaisesRegex(RuntimeError,'dof_index=257'):
            CHECK(times,different,times,coefficients)


class RankLocalMeshOutputRules(unittest.TestCase):
    def test_in_memory_interval_does_not_create_empty_mesh_folder(self):
        # Both SCRIMP's output helper and the Interval mesher are lazy.
        # Regression guard: rank_00X/mesh must not be pre-created solely
        # because this (in-memory) physical pilot chooses an output root.
        domain_fn = next(
            node for node in driver_tree.body
            if isinstance(node, ast.FunctionDef)
            and node.name == "set_tank_domain"
        )
        output_calls = [
            node for node in ast.walk(domain_fn)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "get_output_path"
        ]
        self.assertEqual(len(output_calls), 1)
        call = output_calls[0]
        self.assertEqual(call.args[0].value, "mesh")
        self.assertEqual({
            kw.arg: kw.value.value for kw in call.keywords
        }, {"create": False})
        mesh_source = (DRIVER.parents[1] / "scrimp/utils/mesh.py"
                       ).read_text(encoding="utf-8")
        mesh_tree = ast.parse(mesh_source)
        interval = next(
            node for node in mesh_tree.body
            if isinstance(node, ast.FunctionDef) and node.name == "Interval"
        )
        # Interval uses gf.Mesh(cartesian), unlike Gmsh geometries.
        self.assertFalse(any(
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "_mesh_file"
            for node in ast.walk(interval)
        ))
        self.assertIn('mesh_output_dir=sys.get_output_path("mesh", create=False)',
                      ast.get_source_segment(driver_text, domain_fn))
    
    def test_existing_typed_output_helper_creates_only_on_demand(self):
        output_source = (DRIVER.parents[1] / "scrimp/utils/example_output.py"
                         ).read_text(encoding="utf-8")
        output_tree = ast.parse(output_source)
        name = next(
            node for node in output_tree.body
            if isinstance(node, ast.FunctionDef)
            and node.name == "output_folder"
        )
        local_env = {"Path": Path, "KINDS": frozenset(
            ("png","svg","gif","mesh","log","npz","csv","json"))}
        exec(compile(ast.Module(body=[name], type_ignores=[]),
                     "example_output.py","exec"), local_env)
        with tempfile.TemporaryDirectory() as d:
            root = Path(d) / "rank_002"
            mesh = local_env["output_folder"](root, "mesh", create=False)
            self.assertFalse(root.exists())
            self.assertFalse(mesh.exists())
            created = local_env["output_folder"](root, "mesh", create=True)
            self.assertEqual(created, mesh)
            self.assertTrue(mesh.is_dir())


if __name__ == "__main__":
    unittest.main(verbosity=2)
