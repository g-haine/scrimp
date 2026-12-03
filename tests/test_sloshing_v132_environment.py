# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
#
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Source-only guards for SCRIMP 1.3.2 research and local VS Code runtime."""

import ast
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class SloshingV132Environment(unittest.TestCase):
    def test_research_version_and_source_contract(self):
        tree = ast.parse((ROOT / "setup.py").read_text())
        versions = [
            keyword.value.value
            for call in ast.walk(tree) if isinstance(call, ast.Call)
            for keyword in call.keywords
            if keyword.arg == "version" and isinstance(keyword.value, ast.Constant)
        ]
        self.assertEqual(versions, ["1.3.2"])
        source = (ROOT / "sandbox/sloshing_tank.py").read_text()
        self.assertIn("SCRIMP >=1.3.2 required", source)
        self.assertIn('dt_variables=("alpha_2",)', source)
        self.assertIn('initialization: str = "pseudo"', source)

    def test_vscode_development_uses_local_image(self):
        cfg = json.loads((ROOT / ".devcontainer/devcontainer.json").read_text())
        self.assertEqual(cfg["image"], "scrimp-mpi:research")
        self.assertEqual(cfg["workspaceFolder"], "/work")
        self.assertIn("source=${localWorkspaceFolder}", cfg["workspaceMount"])
        self.assertEqual(
            cfg["customizations"]["vscode"]["settings"]["python.defaultInterpreterPath"],
            "/opt/conda/envs/scrimp/bin/python",
        )
        self.assertEqual(cfg["remoteEnv"]["PYTHONPATH"], "/work")

    def test_local_docker_image_version_guard(self):
        dockerfile = (ROOT / "docker/Dockerfile").read_text()
        builder = (ROOT / "scripts/build-scrimp-local.sh").read_text()
        runner = (ROOT / "scripts/run-scrimp-local.sh").read_text()
        self.assertIn('org.opencontainers.image.version="1.3.2"', dockerfile)
        self.assertIn('SCRIMP_LOCAL_IMAGE:-scrimp-mpi:research', builder)
        self.assertIn('SCRIMP_LOCAL_IMAGE:-scrimp-mpi:research', runner)
        self.assertIn('IMAGE_VERSION', runner)
        self.assertIn('expected 1.3.2', runner)

    def test_research_workflows_manual_and_v132(self):
        workflow_root = ROOT / ".github/workflows"
        for name in (
            "sloshing-tank-research.yml",
            "dae-algebraic-cross-model.yml",
            "getfem-direct-mass-research.yml",
            "getfem-mass-action-bench-research.yml",
            "partial-mass-csr-research.yml",
        ):
            with self.subTest(name=name):
                source = (workflow_root / name).read_text()
                self.assertIn("workflow_dispatch:", source)
                self.assertNotIn("\n  push:", source)
                self.assertNotIn("ghcr.io/g-haine/scrimp:1.3.1", source)
                self.assertIn("ghcr.io/g-haine/scrimp:1.3.2", source)


if __name__ == "__main__":
    unittest.main()
