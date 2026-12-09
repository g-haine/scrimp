# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
"""Offline issue #43 EPS automatic-shift rules; no PETSc or SLEPc required.

Run: python tests/test_rank_reduced_hermitian_eps_auto.py
The real distributed EPS/KKT certificates are still covered by
tests/test_rank_reduced_distributed.py --native-smoke and the physical tank.
"""
import ast
import os
import sys
import types
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np


SOURCE = (Path(__file__).resolve().parents[1]
          / "scrimp/utils/rank_reduced_hermitian_eps.py")
TREE = ast.parse(SOURCE.read_text(encoding="utf-8"), filename=str(SOURCE))

NAMES = {
    "eps_shift_option", "_eps_auto_next_shift", "_UnresolvedEPSGap",
    "_eps_rank_band_status", "direct_eps_nullspaces",
}


def source_only_environment():
    """Execute ONLY pure source functions (never import mpi4py/petsc4py)."""
    env = {"np": np, "os": os}
    nodes = [node for node in TREE.body
             if isinstance(node, (ast.FunctionDef, ast.ClassDef))
             and node.name in NAMES]
    assert len(nodes) == len(NAMES)
    exec(compile(ast.Module(body=nodes, type_ignores=[]),
                 str(SOURCE), "exec"), env)
    return env


class UnsupportedDistributedRankReduction(ValueError):
    pass


class FakeMatrix:
    class Comm:
        def getRank(self):
            return 0
    def getComm(self):
        return self.Comm()


class AutoEPSSelectionRules(unittest.TestCase):
    def setUp(self):
        self.env = source_only_environment()
        # The real distributed module is intentionally not imported:
        # tests must also work in Python environments without PETSc.
        distributed = types.ModuleType("scrimp.utils.rank_reduced_distributed")
        distributed.UnsupportedDistributedRankReduction = (
            UnsupportedDistributedRankReduction)
        self._modules = patch.dict(
            sys.modules,
            {"scrimp.utils.rank_reduced_distributed": distributed})
        self._modules.start()
        self.addCleanup(self._modules.stop)
        self.matrix = FakeMatrix()

    def select(self, fake, *, env_value="auto", norm=1000., cutoff=1e-10):
        self.env["_direct_eps_nullspaces_at_shift"] = fake
        with patch.dict(os.environ, {"SCRIMP_DAE_RANK_EPS_SHIFT": env_value}):
            return self.env["direct_eps_nullspaces"](
                None, self.matrix, norm, cutoff, 8, [])

    def test_refined_mesh_spectral_window_is_missing_zero_not_rank_certificate(self):
        # Original h=0.05, 498-DOF MPI1 tank log. The 18 converged
        # Ritz values lie in a dense nonzero band near 1.6e-6;
        # NONE resolves the near-zero directions expected from h=0.1.
        # Their dimension on this mesh has NOT yet been certified.
        # The old auto algorithm treated the low end at 9.4e-7 as a
        # final rank ambiguity; it never attempted the smaller target.
        threshold=1.0010650124936385e-7
        ritz=[
            1.6028783277264125e-6,1.5299958172801048e-6,
            1.677473669501071e-6,1.4593864401741331e-6,
            1.752679067887177e-6,1.3913229832414522e-6,
            1.8262362908962753e-6,1.3259349801940103e-6,
            1.8934376793285234e-6,1.2632629687872226e-6,
            1.944693709468599e-6,1.9640987745796043e-6,
            1.2033049559169196e-6,1.1460272352282543e-6,
            1.0913844586993934e-6,1.0393195988491913e-6,
            9.897747408927258e-7,9.42688359424407e-7,
        ]
        status=self.env["_eps_rank_band_status"]
        self.assertEqual(status(ritz,threshold,auto=True),
                         "missing_zero_target")
        self.assertEqual(status(ritz,threshold,auto=False),"ambiguous")
        retry=self.env["_eps_auto_next_shift"](
            16*threshold,threshold,min(ritz))
        self.assertAlmostEqual(retry,min(ritz)/4)
        self.assertGreater(retry,2*threshold)
        # Once zero directions were actually sampled, a Ritz value in
        # the margin must still be rejected. The rank gate is unchanged.
        self.assertEqual(
            status([0.,1e-19,*ritz],threshold,auto=True),"ambiguous")
        self.assertEqual(
            status([0.,1e-19,2e-6,-2e-6],threshold,auto=True),
            "clear")

    def test_refined_mesh_retry_still_requires_full_second_certificate(self):
        calls=[]
        cls=self.env["_UnresolvedEPSGap"]
        threshold=1e-7
        first=9.42688359424407e-7
        def fake(slepc,mat,norm,cutoff,cap,keep,shift,**kwargs):
            calls.append((float(shift),kwargs["allow_missing_zero_retry"]))
            if len(calls)==1:
                raise cls([1.6e-6,1.1e-6,first],shift,threshold,
                          [{"requested":18}],first,
                          reason="positive_target_missed_zero_eigenspace")
            return {"shift":shift,"spectral_gap":5e-7}
        outcome=self.select(fake)
        self.assertEqual(len(calls),2)
        self.assertTrue(all(allow for _,allow in calls))
        self.assertAlmostEqual(calls[1][0],first/4)
        self.assertEqual(
            outcome["shift_selection"]["search_history"][0]["result"],
            "positive_target_missed_zero_eigenspace")

        # No successful nullspace certification => bounded fail closed.
        calls.clear()
        def always_bad(slepc,mat,norm,cutoff,cap,keep,shift,**kwargs):
            calls.append(float(shift))
            raise cls([1.6e-6,first],shift,threshold,
                      [{"requested":18}],first,
                      reason="positive_target_missed_zero_eigenspace")
        with self.assertRaisesRegex(ValueError,"FAILED CLOSED"):
            self.select(always_bad)
        self.assertGreaterEqual(len(calls),1)
        self.assertLessEqual(len(calls),4)

    def test_auto_uses_observed_positive_gap_and_retains_rank_cutoff(self):
        # Actual high-nu tank-scale figures: threshold=1e-7,
        # first nonzero sigma=1.77139163e-6 and two null directions.
        calls = []
        gap = 1.77139163e-6
        threshold = 1e-7
        error_cls = self.env["_UnresolvedEPSGap"]
        def fake(slepc, mat, norm, cutoff, cap, keep, shift, **kwargs):
            calls.append((norm, cutoff, cap, float(shift)))
            if len(calls) == 1:
                raise error_cls(
                    [0., 0., 0., 0., gap, 2e-6],
                    shift, threshold, [{"requested": 18}], gap)
            self.assertLess(2*shift, gap)
            return {"shift": float(shift), "spectral_gap": gap,
                    "w": [object(), object()], "v": [object(), object()]}
        selected = self.select(fake)
        self.assertEqual(selected["shift_selection"]["mode"], "auto")
        self.assertEqual(selected["shift_selection"]["search_trials"], 2)
        self.assertEqual(len(calls), 2)
        self.assertEqual([x[1] for x in calls], [1e-10, 1e-10])
        self.assertEqual([x[2] for x in calls], [8, 8])
        self.assertAlmostEqual(calls[0][3], 16*threshold)
        self.assertAlmostEqual(calls[1][3], gap/4)
        self.assertAlmostEqual(selected["shift_selection"]["rank_threshold"], threshold)
        self.assertEqual(selected["shift_selection"]["attempted_shifts"],
                         [calls[0][3], calls[1][3]])

    def test_rank_ambiguity_fails_closed_without_retry(self):
        calls = []
        def fake(slepc, mat, norm, cutoff, cap, keep, shift, **kwargs):
            calls.append(shift)
            raise UnsupportedDistributedRankReduction(
                "Jaa rank ambiguous near cutoff")
        with self.assertRaisesRegex(ValueError, "rank ambiguous"):
            self.select(fake)
        self.assertEqual(len(calls), 1)

    def test_unresolved_gap_bounded_and_never_relaxes_cutoff(self):
        calls = []
        error_cls = self.env["_UnresolvedEPSGap"]
        def fake(slepc, mat, norm, cutoff, cap, keep, shift, **kwargs):
            calls.append((cutoff, float(shift)))
            raise error_cls([0., 0., 0., 0.], shift, 1e-7,
                            [{"requested": 18}], 0.)
        with self.assertRaisesRegex(ValueError, "FAILED CLOSED"):
            self.select(fake)
        self.assertGreaterEqual(len(calls), 1)
        self.assertLessEqual(len(calls), 4)
        self.assertTrue(all(cutoff == 1e-10 for cutoff, shift in calls))
        self.assertTrue(all(shift > 2e-7 for cutoff, shift in calls))

    def test_manual_shift_preserves_old_strict_gate(self):
        def fake(slepc, mat, norm, cutoff, cap, keep, shift, **kwargs):
            return {"shift": shift, "spectral_gap": 1.77139163e-6}
        with self.assertRaisesRegex(ValueError, "Unsafe direct EPS shift"):
            self.select(fake, env_value="4e-7")
        result = self.select(fake, env_value="4e-7", cutoff=2e-11)
        self.assertEqual(result["shift_selection"]["mode"], "manual")
        self.assertEqual(result["shift_selection"]["search_trials"]
                         if "search_trials" in result["shift_selection"]
                         else 1, 1)
        self.assertAlmostEqual(result["shift"], 4e-7)

    def test_missing_shift_does_not_change_default(self):
        self.env["_direct_eps_nullspaces_at_shift"] = lambda *a, **k: None
        with patch.dict(os.environ, {"SCRIMP_DAE_RANK_EPS_SHIFT": ""},
                        clear=False):
            with self.assertRaisesRegex(ValueError, "positive finite"):
                self.env["direct_eps_nullspaces"](
                    None, self.matrix, 1000., 1e-10, 8, [])

    def test_shift_floor_prevents_near_singular_invert(self):
        select = self.env["_eps_auto_next_shift"]
        self.assertAlmostEqual(
            select(16e-7, 1e-7, 1.77139163e-6),
            1.77139163e-6/4)
        self.assertIsNone(select(4e-7, 1e-7, 0.))
        with self.assertRaises(ValueError):
            select(1., float("nan"), 2.)
        with self.assertRaises(ValueError):
            select(-1., 1e-7, 2.)

    def test_source_keeps_real_spectral_and_kkt_certification(self):
        src = SOURCE.read_text(encoding="utf-8")
        self.assertIn("_check_certificate(absolute, norm, cutoff, 2*cap)", src)
        self.assertIn(
            "_eps_rank_band_status(\n            eigenvalues, threshold, allow_missing_zero_retry)",
            src)
        self.assertIn('reason="positive_target_missed_zero_eigenspace"',src)
        self.assertIn("_certify_null_bases(", src)
        self.assertIn("EPS.Which.TARGET_MAGNITUDE", src)
        self.assertIn("SLEPc", src.replace("slepc", "SLEPc"))
        self.assertIn("setFactorSolverType(\"mumps\")", src)
        self.assertIn("ISSUE43_EPS_AUTO_SHIFT", src)
        self.assertNotIn("SCRIMP_DAE_RANK_RELATIVE_CUTOFF =", src)


if __name__ == "__main__":
    unittest.main(verbosity=2)
