#!/usr/bin/env python3
"""Source-only v1.3.2 Docker-first distribution and research-isolation guards."""
from pathlib import Path
import json
import unittest

ROOT = Path(__file__).resolve().parents[1]
DIGEST = "sha256:8c73b8c1b2d2a56c5f211546e4849080ce1bd2fbd77056ca80b6b0dfea6c9dd8"


class V132DistributionSource(unittest.TestCase):
    def test_native_base_is_immutable_and_image_history_flattened(self):
        dockerfile = (ROOT / "docker/Dockerfile.v132-release").read_text()
        self.assertIn("ghcr.io/g-haine/scrimp:1.3.1@" + DIGEST, dockerfile)
        self.assertIn("FROM scratch AS release", dockerfile)
        self.assertIn("COPY --from=sanitized-runtime / /", dockerfile)
        self.assertIn("rm -rf /workspace/scrimp", dockerfile)
        self.assertIn("pip uninstall -y scrimp", dockerfile)
        self.assertIn("org.opencontainers.image.revision", dockerfile)
        self.assertIn('org.opencontainers.image.version="1.3.2"', dockerfile)
        self.assertNotIn("COPY . ", dockerfile)

    def test_research_not_shipped_and_docker_context_allows_release_file(self):
        for name in (
            "sandbox/sloshing_tank.py",
            "sandbox/tank_convergence.py",
            "sandbox/README_lumped_tank.md",
        ):
            self.assertFalse((ROOT / name).exists(), name)
        audit = (ROOT / "scripts/audit-v130-docker-context.py").read_text()
        self.assertIn('"docker/Dockerfile.v132-release"', audit)
        self.assertIn('"docker/Dockerfile.v132-release"', audit.split("REQUIRED =", 1)[1])

    def test_version_matched_user_project_and_documentation(self):
        config = json.loads(
            (ROOT / "project-template/.devcontainer/devcontainer.json").read_text()
        )
        self.assertEqual(config["image"], "ghcr.io/g-haine/scrimp:1.3.2")
        for filename in (
            "README.md",
            "docs/source/install.rst",
            "docs/source/vscode.rst",
            "project-template/README.md",
        ):
            with self.subTest(filename=filename):
                contents = (ROOT / filename).read_text()
                self.assertIn("scrimp-project-template-v1.3.2.zip", contents)
                self.assertIn("ghcr.io/g-haine/scrimp:1.3.2", contents)
                self.assertIn("1.3.1", contents, "historical stable remains documented")

    def test_no_automatic_legacy_publication(self):
        publisher = (
            ROOT / ".github/workflows/v131-publish.yml"
        ).read_text()
        self.assertIn("on:\n  workflow_dispatch:", publisher)
        self.assertNotIn("\n  push:\n", publisher)
        self.assertNotIn("\n  pull_request:\n", publisher)

    def test_local_gate_never_publishes(self):
        runner = (ROOT / "scripts/run-v132-distribution-local.sh").read_text()
        self.assertIn("audit-v130-docker-context.py", runner)
        self.assertIn("Dockerfile.v132-release", runner)
        self.assertIn("smoke_modern_stack.py", runner)
        self.assertIn("simulations/first_simulation.py", runner)
        self.assertIn("simulations/mpi_check.py", runner)
        self.assertNotIn("docker push", runner)
        self.assertNotIn("docker system prune", runner)


if __name__ == "__main__":
    unittest.main()
