# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Column-selective nonlinear dt bricks.

A nonlinear weak primitive Q(z) gives the GetFEM tangent DQ(z).  If
only selected variables are time-differentiated, the actual mass is
DQ(z) P, where P selects their global FE coefficient columns.
The Newton derivative of DQ(z) P zd uses the FULL Hessian contracted
with P zd; the Hessian's output columns must not be masked.
"""

import numpy as np


def time_column_mask(gf_model, names, total):
    """Resolve explicit time-differentiated FE variables by global intervals."""
    mask = np.zeros(int(total), dtype=bool)
    for name in names:
        start, width = gf_model.interval_of_variable(name)
        start, width = int(start), int(width)
        if start < 0 or width <= 0 or start + width > total:
            raise ValueError(f"Invalid differential FE interval: {name}")
        if np.any(mask[start:start + width]):
            raise ValueError(f"Overlapping differential FE interval: {name}")
        mask[start:start + width] = True
    if not np.any(mask):
        raise ValueError("Nonlinear dt variable selection is empty")
    return mask


def project_time_direction(zd, mask):
    """Copy a distributed PETSc derivative and zero NON-selected columns."""
    direction = zd.copy()
    lo, hi = direction.getOwnershipRange()
    selected = np.asarray(mask[lo:hi], dtype=bool)
    values = direction.getArray()
    if len(values) != len(selected):
        direction.destroy()
        raise ValueError("PETSc derivative ownership does not match FE mask")
    values[~selected] = 0
    return direction


def retain_time_columns(mat, mask):
    """Set unselected entries to zero in locally owned PETSc CSR rows.

    Keep structural zeros and the existing PETSc matrix handle so that
    later changing nonlinear patterns are safe under the COO bridge.
    """
    ptr, cols, _ = mat.getValuesCSR()
    lo, hi = mat.getOwnershipRange()
    if len(ptr) != hi - lo + 1:
        raise ValueError("PETSc CSR ownership mismatch")
    ncols = mat.getSize()[1]
    if len(mask) != ncols:
        raise ValueError("Nonlinear mass column mask length mismatch")
    if len(cols) and (np.min(cols) < 0 or np.max(cols) >= ncols):
        raise ValueError("Nonlinear mass CSR has invalid column indices")
    # petsc4py Mat.setValuesCSR inserts all locally owned rows at once,
    # including off-process columns in MPIAIJ. Avoid one Python -> PETSc
    # crossing per sparse row when the selected pattern changes.
    #
    # Keep structural zero entries and the source matrix's dtype. The
    # original per-row path remains only for lightweight mock matrices
    # that do not provide the native petsc4py interface.
    if hasattr(mat, "setValuesCSR"):
        _, _, values = mat.getValuesCSR()
        filtered = np.asarray(values).copy()
        filtered[~mask[np.asarray(cols, dtype=np.int64)]] = 0
        if len(filtered):
            mat.setValuesCSR(ptr, cols, filtered)
    else:
        for row in range(hi - lo):
            segment = cols[ptr[row]:ptr[row + 1]]
            unwanted = segment[~mask[segment]]
            if len(unwanted):
                mat.setValues(
                    [int(lo + row)], unwanted,
                    np.zeros(len(unwanted), dtype=np.float64),
                )
    mat.assemble()
