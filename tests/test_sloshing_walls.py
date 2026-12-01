# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Source-level SCRIMP sloshing boundary-port tests (no GetFEM/PETSc required)."""

import importlib.util
import subprocess
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "sandbox" / "sloshing_tank.py"
SPEC = importlib.util.spec_from_file_location("sloshing_walls_under_test", SCRIPT)
tank_script = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = tank_script
SPEC.loader.exec_module(tank_script)


class StubSCRIMP:
    @staticmethod
    def Control_Port(*args, **kwargs):
        return ("port", args, kwargs)

    @staticmethod
    def FEM(*args, **kwargs):
        return ("fem", args, kwargs)

    @staticmethod
    def Brick(*args, **kwargs):
        return ("brick", args, kwargs)


class RecordingSystem:
    def __init__(self):
        self.ports = []
        self.fems = []

    def add_control_port(self, port):
        self.ports.append(port)

    def add_FEM(self, fem):
        self.fems.append(fem)


class WallBoundaryTests(unittest.TestCase):
    def test_two_distinct_boundary_control_ports(self):
        system = RecordingSystem()
        tank_script.add_closed_wall_ports(system, StubSCRIMP)
        self.assertEqual(len(system.ports), 2)
        self.assertEqual(len(system.fems), 2)
        for k, (side, suffix, region) in enumerate(tank_script.WALL_BOUNDARIES):
            kind, args, kwargs = system.ports[k]
            self.assertEqual(kind, "port")
            self.assertEqual(args[0], f"Wall {side}")
            self.assertEqual(args[1], f"U_{suffix}")
            self.assertEqual(args[3], f"Y_{suffix}")
            self.assertEqual(kwargs["region"], region)
            self.assertEqual(kwargs["position"], "flow")
            self.assertEqual(system.fems[k][1], (f"Wall {side}", 1, "CG"))

    def test_skew_boundary_reaction_and_constraint_forms(self):
        bricks = tank_script.closed_wall_bricks(StubSCRIMP)
        self.assertEqual(len(bricks), 6)
        for k, (side, suffix, region) in enumerate(tank_script.WALL_BOUNDARIES):
            group = bricks[3*k:3*k+3]
            self.assertEqual(
                [(part[1][1], part[1][2], part[2]["position"]) for part in group],
                [
                    (f"U_{suffix}*Test_Y_{suffix}", [region], "flow"),
                    (f"Y_{suffix}*Test_alpha_2", [region], "effort"),
                    (f"-e_u*Test_Y_{suffix}", [region], "effort"),
                ],
            )
            # No alpha_2=0 clamp: it would prescribe zero ABSOLUTE
            # velocity instead of zero velocity relative to the tank.
            self.assertTrue(all("alpha_2*Test_Y" not in p[1][1] for p in group))

    def test_cli_exposes_wall_mode_without_importing_solver(self):
        run = subprocess.run(
            [sys.executable, str(SCRIPT), "--help"],
            cwd=ROOT, capture_output=True, text=True, check=True,
        )
        self.assertIn("--walls {open,closed}", run.stdout)

    def test_closed_wall_option_is_validated_by_argparse(self):
        run = subprocess.run(
            [sys.executable, str(SCRIPT), "--walls", "unknown", "--mode", "solve"],
            cwd=ROOT, capture_output=True, text=True,
        )
        self.assertEqual(run.returncode, 2)
        self.assertIn("invalid choice", run.stderr)


if __name__ == "__main__":
    unittest.main()
