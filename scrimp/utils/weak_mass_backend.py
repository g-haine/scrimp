# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Guarded, opt-in GetFEM weak mass residual and exact Newton tangent.

Only a complete set of simple nonlinear flow dt bricks with explicit
FE-state dt_variables is supported. Anything else uses the qualified
matrix+FD path, including lumped/global rate variables and unannotated
legacy dt bricks. No special physics or individual state names are used.

For each eligible primitive Q, assemble the weak action
    R = DQ(z)[P zdot]
and its GetFEM exact tangent
    J = D2Q(z)[.,P zdot] + shift DQ(z)P.
GetFEM auxiliary rate/base/shift are DATA, not unknowns.
"""

from dataclasses import dataclass

import getfem as gf
import numpy as np
from petsc4py import PETSc

from scrimp.utils.linalg import convert_gmm_to_petsc
from scrimp.utils.weak_mass_expression import lower_simple_selective_mass


@dataclass(frozen=True)
class _BrickForm:
    brick: object
    expression: str


class SimpleWeakMassBackend:
    RATE_PREFIX = "scrimpWeakRate_"
    BASE_PREFIX = "scrimpWeakBase_"
    SHIFT_NAME = "scrimpWeakShift"

    @classmethod
    def try_create(cls, system):
        bricks = [b for b in system.bricks.values()
                  if b.get_dt() and not b.get_linear()]
        if not bricks:
            return None
        forms, selected = [], {}
        model = system.gf_model
        states = set(system.states)
        for brick in bricks:
            names = brick.get_dt_variables()
            if (names is None or brick.get_position() != "flow"
                    or any(name not in states for name in names)):
                return None
            expression = lower_simple_selective_mass(
                brick.get_form(), names, rate_prefix=cls.RATE_PREFIX,
                base_prefix=cls.BASE_PREFIX, shift_name=cls.SHIFT_NAME,
            )
            if expression is None:
                return None
            # A normal FE state is required. All unsupported global
            # or localized data retain the original matrix path.
            for name in names:
                if name in selected:
                    continue
                try:
                    mf = model.mesh_fem_of_variable(name)
                    start, count = model.interval_of_variable(name)
                    start, count = int(start), int(count)
                    if count <= 0 or int(mf.nbdof()) != count:
                        return None
                except (ValueError, KeyError, RuntimeError, TypeError):
                    return None
                selected[name] = (mf, start, count)
            # If test normalization contains ANY model unknown, its
            # derivative cannot be dropped. Fail closed.
            suffix = brick.get_form().split("Test_", 1)[-1]
            if "/" in suffix and any(
                word.strip() in states for word in suffix.split("/")[1:]
            ):
                return None
            forms.append(_BrickForm(brick, expression))
        reserved = {cls.SHIFT_NAME}
        for name in selected:
            reserved.update((cls.RATE_PREFIX + name, cls.BASE_PREFIX + name))
        if any(any(word in b.get_form() for word in reserved) for b in bricks):
            return None
        return cls(system, forms, selected)

    def __init__(self, system, forms, selected):
        self.system = system
        self.forms = tuple(forms)
        self.selected = dict(selected)
        self.count = int(system.gf_model.nbdof())
        self.rate_global = system.GlobalVec.duplicate()
        self.scratch = system.nl_mass.duplicate(copy=True)
        for name, (mf, _, count) in self.selected.items():
            zero = np.zeros(count)
            system.gf_model.add_initialized_fem_data(
                self.RATE_PREFIX + name, mf, zero
            )
            system.gf_model.add_initialized_fem_data(
                self.BASE_PREFIX + name, mf, zero
            )
        system.gf_model.add_initialized_data(self.SHIFT_NAME, [0.])

    def _set_data(self, zd, shift):
        system = self.system
        system.Scatter[0].scatter(zd, self.rate_global)
        values = np.asarray(self.rate_global.getArray(readonly=True))
        if (np.iscomplexobj(values)
                and np.max(np.abs(values.imag), initial=0.) > 1e-12):
            raise ValueError("Non-real weak mass rates")
        values = values.real
        model = system.gf_model
        for name, (_, start, count) in self.selected.items():
            model.set_variable(
                self.RATE_PREFIX + name,
                np.array(values[start:start+count], dtype=float, copy=True),
            )
            model.set_variable(
                self.BASE_PREFIX + name,
                np.asarray(model.variable(name), dtype=float).copy(),
            )
        model.set_variable(self.SHIFT_NAME, np.array([float(shift)]))

    def add_residual(self, zd, output):
        self._set_data(zd, 0.)
        system = self.system
        model = system.gf_model
        lo, hi = output.getOwnershipRange()
        own = np.zeros(hi - lo)
        for item in self.forms:
            brick = item.brick
            mim = system.domain._int_method[brick.get_mesh_id()]
            for region in brick.get_assembly_regions():
                data = np.asarray(
                    gf.asm("generic", mim, 1, item.expression, region, model)
                )
                if data.size != self.count:
                    raise ValueError("Wrong GetFEM mass action size")
                if np.iscomplexobj(data):
                    if np.max(np.abs(data.imag), initial=0.) > 1e-12:
                        raise ValueError("Non-real GetFEM weak mass action")
                    data = data.real
                own += data[lo:hi]
        # GetFEM has already globally reduced the replicated vector.
        output.getArray()[:] += own

    def add_jacobian(self, zd, shift, target):
        self._set_data(zd, shift)
        system = self.system
        model = system.gf_model
        structure = PETSc.Mat.Structure.DIFFERENT_NONZERO_PATTERN
        for item in self.forms:
            brick = item.brick
            mim = system.domain._int_method[brick.get_mesh_id()]
            for region in brick.get_assembly_regions():
                gf_tangent = gf.asm(
                    "generic", mim, 2, item.expression, region, model
                )
                convert_gmm_to_petsc(
                    gf_tangent, self.scratch,
                    profiler=system.profiler,
                    profile_label=(
                        f"{system._profile_phase}.bridge.weak_mass_jacobian"
                    ),
                    distributed_coo_eligible=True,
                )
                target.axpy(1., self.scratch, structure=structure)
        target.assemble()
