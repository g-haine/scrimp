# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""The imported source version must take precedence over stale wheel metadata."""

import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from sandbox.sloshing_tank import _runtime_scrimp_version

ROOT = Path(__file__).resolve().parents[1]


class SloshingRuntimeVersionTests(unittest.TestCase):
    def test_checkout_is_not_rejected_by_stale_wheel_metadata(self):
        source = SimpleNamespace(
            __file__=str(ROOT / "scrimp" / "__init__.py")
        )
        with patch("importlib.metadata.version", return_value="1.2.0") as metadata:
            self.assertEqual(_runtime_scrimp_version(source), "1.3.2")
            metadata.assert_not_called()

    def test_installed_wheel_still_uses_its_own_version(self):
        other = SimpleNamespace(__file__="/opt/old/scrimp/__init__.py")
        with patch("importlib.metadata.version", return_value="1.2.0") as metadata:
            self.assertEqual(_runtime_scrimp_version(other), "1.2.0")
            metadata.assert_called_once_with("scrimp")


if __name__ == "__main__":
    unittest.main()
