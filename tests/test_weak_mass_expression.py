# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Pure-Python acceptance of restricted GetFEM weak mass lowering."""

import importlib.util
from pathlib import Path
import unittest

PATH = Path(__file__).resolve().parents[1] / "scrimp/utils/weak_mass_expression.py"
spec = importlib.util.spec_from_file_location("scrimp_weak_mass_expr", PATH)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
lower = module.lower_simple_selective_mass


class WeakMassLowering(unittest.TestCase):
    def test_selective_momentum(self):
        actual=lower("h*p.Test_p",("p",))
        self.assertIn("Diff((h*p),p,",actual)
        self.assertIn(").Test_p",actual)
        self.assertIn("issue39Rate_p",actual)
        self.assertIn("issue39Base_p",actual)
        self.assertNotIn("Diff((h*p.Test_p)",actual)

    def test_nonpolynomial_and_lumped_normalization(self):
        scalar=lower("1/h*Test_h",("h",))
        self.assertIn("Diff((1/h),h,",scalar)
        lump=lower("WallInertia*om*Test_om/A",("om",))
        self.assertIn("Diff(((WallInertia*om)/A),om,",lump)
        self.assertIn("*Test_om",lump)
        self.assertNotIn("Test_om/A",lump)

    def test_state_dependent_normalization_is_differentiated(self):
        expression = lower("om*om*Test_om/om", ("om",))
        self.assertIn("Diff(((om*om)/om),om,", expression)
        self.assertNotIn("Test_om/om", expression)

    def test_independent_selected_variables(self):
        expression=lower("h*p.Test_p",("p","h"))
        self.assertEqual(expression.count("Diff(("),2)
        self.assertEqual(expression.count("Test_p"),2)

    def test_fallback_is_explicit(self):
        for form in (
            "h*p.Test_p + h*Test_h",
            "h*Grad_Test_h",
            "h*p:Test_p",
            "h*Test_h + 1",
            "sin(h)*Test_h + cos(h)*Test_h",
            "Grad_h.Grad_Test_h",
            "p.Test_p/(1+h)",
        ):
            with self.subTest(form=form):
                self.assertIsNone(lower(form,("h",)))

    def test_invalid_selector_rejected(self):
        for selector in ((),("h","h"),("h);import os",),("h",3)):
            with self.subTest(selector=selector):
                with self.assertRaises((ValueError,TypeError)):
                    lower("h*h*Test_h",selector)

    def test_flow_sign_respected(self):
        self.assertTrue(lower("h*Test_h",("h",)).startswith("-("))
        self.assertFalse(lower("h*Test_h",("h",),flow=False).startswith("-("))


if __name__=="__main__":
    unittest.main()
