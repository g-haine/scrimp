# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Strict opt-in lowering of simple selective weak mass forms for GetFEM.

A nonlinear primitive `Q(z,Test_row) = C(z) op Test_row / scale`
is differentiated ONLY in its test-free coefficient `C(z)`.
The selected directional derivatives are then multiplied by the
original test function. GetFEM's `Diff` is *not* directly applied
to a weak expression containing `Test_`: that operation produced
an erroneous factor two on the native issue #39 audit.

This module recognizes one weak test factor in one product, with
optional scalar normalization. It deliberately refuses sums, gradients
of test functions, tensor contractions and other structures needing
a real GWFL abstract syntax tree. Fallback to the existing matrix
path in production for every unsupported form. Nothing is silently
rewritten or rescaled.
"""

import re


_NAME = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
_PRODUCT = re.compile(
    r"^\s*(?P<coef>.+?)"
    r"(?P<op>[*.])\s*Test_(?P<test>[A-Za-z_][A-Za-z0-9_]*)"
    r"(?P<normalization>(?:\s*/\s*[A-Za-z_][A-Za-z0-9_]*)*)"
    r"\s*$",
    re.DOTALL,
)


def lower_simple_selective_mass(
    expression, dt_variables, *, flow=True,
    rate_prefix="issue39Rate_", base_prefix="issue39Base_",
    shift_name="issue39Shift",
):
    """Return exact mass-action+TS-shift weak form, or None if unsupported.

    Supports `C(z)*Test_u`, `C(z).Test_u` with /symbol normalization.
    `C(z)` may be nonlinear/non-polynomial and depend on many states.
    The method handles selected state derivatives one at a time.

    The caller must register rate and base coefficients as GetFEM
    model *data* (not solver variables), in exactly the corresponding
    state spaces; update them from each PETSc Newton trial. The caller
    also registers the scalar shift data. For a residual evaluation,
    setting the shift to zero is equivalent to using base=current z.
    """
    if not isinstance(expression,str):
        raise TypeError("Weak form must be a GWFL string")
    if (not isinstance(dt_variables,(tuple,list)) or not dt_variables
            or len(set(dt_variables)) != len(dt_variables)
            or not all(isinstance(x,str) and _NAME.fullmatch(x)
                       for x in dt_variables)):
        raise ValueError("Selected derivative variables must be distinct names")
    if not isinstance(flow,bool):
        raise TypeError("flow must be a boolean")
    if not all(_NAME.fullmatch(x) for x in
               (rate_prefix+"x",base_prefix+"x",shift_name)):
        raise ValueError("Invalid generated GetFEM data name")
    match=_PRODUCT.fullmatch(expression)
    if match is None:
        return None
    coefficient=match["coef"].strip()
    if not coefficient or "Test_" in coefficient or "Test2_" in coefficient:
        return None
    # A true weak primitive must be linear in one test factor.
    # Any nontrivial operations AFTER the test need a full parser;
    # normalize only by simple scalar macro names, as qualified.
    join,test,normalization=(
        match["op"], match["test"], match["normalization"]
    )
    # Move a trailing scalar normalization INTO the differentiated
    # coefficient, not after Test_*. This retains the product rule even
    # when the denominator is a GetFEM model unknown (or a macro of it).
    # Eg. Q=om**2*Test_om/A -> D(om**2/A), not D(om**2)/A.
    if normalization:
        coefficient = f"({coefficient}){normalization}"
    derivatives=[]
    for var in dt_variables:
        rate=f"{rate_prefix}{var}"
        base=f"{base_prefix}{var}"
        direction=f"({rate}+{shift_name}*({var}-{base}))"
        derivatives.append(
            f"(Diff(({coefficient}),{var},{direction})"
            f"{join}Test_{test})"
        )
    result=" + ".join(derivatives)
    return f"-({result})" if flow else f"({result})"
