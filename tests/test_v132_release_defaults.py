# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
#
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Fail-closed v1.3.2 release-source contracts; native tests run separately."""

import ast
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class V132Defaults(unittest.TestCase):
    def test_release_source_version(self):
        source = (ROOT / "setup.py").read_text(encoding="utf-8")
        self.assertIn('version="1.3.2"', source)

    def test_algebraic_remains_default_with_generic_backend(self):
        src = (ROOT / "scrimp" / "dphs.py").read_text(encoding="utf-8")
        self.assertIn('"init_step_ts_type", "algebraic"', src)
        self.assertIn('"SCRIMP_DAE_ALGEBRAIC_BACKEND", "auto"', src)
        self.assertIn('"sparse"', src)
        self.assertIn('initialize_linear_algebraic(self)', src)
        self.assertIn('initialize_sparse_index_reduced_algebraic', src)
        self.assertIn('initialize_index_reduced_algebraic', src)
        self.assertIn('"pseudo"', src)

    def test_exact_getfem_is_selected_by_default_and_can_be_disabled(self):
        src = (ROOT / "scrimp" / "dphs.py").read_text(encoding="utf-8")
        self.assertIn('"SCRIMP_NONLINEAR_MASS_WEAK", "auto"', src)
        self.assertIn('if mode not in ("0", "1", "auto")', src)
        self.assertIn('mode == "0" or self.linear_mass', src)
        self.assertIn('if not self.linear_mass and weak_mass is None:', src)
        self.assertIn('self._add_nonlinear_mass_hessian_fd', src)
        self.assertIn('weak_mass.add_jacobian(zd, sig, target)', src)
        self.assertIn('weak_mass.add_residual(zd, F)', src)
        self.assertIn('getattr(self, "_profile_phase", None) == "initial"', src)

    def test_weak_mass_fallback_is_whole_model(self):
        p = ROOT / "scrimp" / "utils" / "weak_mass_backend.py"
        src = p.read_text(encoding="utf-8")
        ast.parse(src, filename=str(p))
        self.assertIn('return None', src)
        self.assertIn('brick.get_dt_variables()', src)
        self.assertIn('system.lumped_variables', src)
        self.assertIn('lower_simple_selective_mass', src)

    def test_no_physical_research_code_or_workflow_added(self):
        """Check release changes, not historical research files."""
        import subprocess

        base = "10a68acd56a29c22a1be79323850de03d14af525"

        changed = subprocess.check_output(
            ["git", "diff", "--name-status", base, "--"],
            cwd=ROOT,
            text=True,
        ).splitlines()

        self.assertTrue(changed)

        research = {
            "sandbox/sloshing_tank.py",
            "sandbox/tank_convergence.py",
            "sandbox/README_lumped_tank.md",
        }
        deleted = set()

        for line in changed:
            fields = line.split("\t")
            self.assertEqual(len(fields), 2, line)
            status, filename = fields

            if filename in research:
                self.assertEqual(status, "D", line)
                deleted.add(filename)
                continue

            if filename == ".github/workflows/v131-publish.yml":
                self.assertEqual(status, "M", line)

                baseline = subprocess.check_output(
                    ["git", "show", f"{base}:{filename}"],
                    cwd=ROOT,
                    text=True,
                )
                current = (ROOT / filename).read_text(
                    encoding="utf-8"
                )

                old_body = baseline.split(
                    "\nconcurrency:", 1
                )[1]
                new_body = current.split(
                    "\nconcurrency:", 1
                )[1]

                self.assertEqual(new_body, old_body)
                self.assertIn(
                    "on:\n  workflow_dispatch:\n",
                    current,
                )
                self.assertNotIn("\n  push:\n", current)
                continue

            if filename == ".github/workflows/v132-publish.yml":
                self.assertEqual(status, "A", line)
                publisher = (ROOT / filename).read_text(encoding="utf-8")
                self.assertIn("on:\n  workflow_dispatch:", publisher)
                self.assertNotIn("\n  push:\n", publisher)
                self.assertNotIn("\n  pull_request:\n", publisher)
                continue

            lower = filename.lower()
            self.assertNotIn("sloshing", lower)
            self.assertNotIn("tank_convergence", lower)
            self.assertFalse(filename.startswith("examples/published/"))
            self.assertFalse(filename.startswith(".github/workflows/"))

        self.assertEqual(deleted, research)

        for filename in research:
            self.assertFalse((ROOT / filename).exists(), filename)


    def test_distribution_package_allowlist(self):
        source = (ROOT / "setup.py").read_text(encoding="utf-8")
        self.assertIn(
            'packages=setuptools.find_packages(include=["scrimp", "scrimp.*"])',
            source,
        )


if __name__ == "__main__":
    unittest.main()
