SCRIMP v1.3.2 numerical defaults (release candidate)
====================================================

.. warning::

   This chapter documents an **unreleased candidate**. Local numerical,
   packaging, source-isolated and MPI acceptance has succeeded, but the
   official GHCR image and GitHub release have not yet been verified
   and published.

Consistent DAE initialization
-----------------------------

The default ``init_step_ts_type="algebraic"`` preserves prescribed
**differential** initial coefficients. In v1.3.1 the default was already
available for qualifying linear problems. The v1.3.2 candidate extends
that selection to selected nonlinear, semi-explicit DAEs, after checking
structural feasibility.

- Linear systems retain the existing distributed PETSc projection.
- Small nonlinear systems on one rank use a rank-revealing dense
  reference implementation; larger systems and MPI use a distributed
  sparse PETSc backend.
- The admissible class is restricted to regular real semi-explicit
  mass operators and supported index-reduced constraints. Singular
  inconsistent/higher-index cases must fail explicitly.
- There is **no** hidden pseudo-time fallback. A user may explicitly
  request the historical ``init_step_ts_type="pseudo"`` if appropriate.

Research diagnostics can choose
``SCRIMP_DAE_ALGEBRAIC_BACKEND=auto|dense|sparse``. The default is
``auto``. This does not change the public initializer keyword.

Exact weak mass action and tangent
----------------------------------

When **every** nonlinear time-mass brick has a supported weak form and
an explicit ``dt_variables`` selector, SCRIMP now tries the GetFEM
symbolic weak action and its exact tangent. This removes nonlinear mass
matrix construction from ``IFunction`` and the centered finite-difference
mass Hessian from ``IJacobian`` in the supported path.

For admissible weak primitives :math:`Q_b(z)` and time-rate selection
:math:`P_b`, the mass terms are

.. math::

   F_{b,\mathrm{mass}} = DQ_b(z)\,P_b\dot z

.. math::

   J_{b,\mathrm{mass}} = D^2Q_b(z)[\cdot,P_b\dot z]
   + \sigma DQ_b(z)P_b

where :math:`\sigma` is the PETSc implicit-Jacobian shift.

The default ``SCRIMP_NONLINEAR_MASS_WEAK=auto`` prefers this exact GetFEM
path **only when applicable**. Use ``SCRIMP_NONLINEAR_MASS_WEAK=0`` to
force the v1.3.1 matrix/finite-difference pathway for A/B validation.
``SCRIMP_NONLINEAR_MASS_WEAK=1`` explicitly requests weak assembly,
but still falls back safely for unsupported forms.

.. important::

   There is no claim of an exact GetFEM tangent for **all** possible
   GWFL forms. Nonrecognized expressions and unannotated legacy time
   bricks retain the existing qualified matrix/finite-difference path.
   No physical equation or ``dt_variables`` selection is rewritten.

Boundary-localized FE rates, arbitrary tensor weak forms and higher-index
DAEs require further qualification. Automatic selection never enables
this optimized path while SCRIMP's DAE initializer needs to inspect the
full nonlinear mass matrix.

Local validation before publication
-----------------------------------

The release source is prepared in the existing local Git checkout,
without including the ongoing sloshing-tank research. Run the contained
``scripts/run-v132-local-qualification.sh`` with ``--quick`` then
``--all`` inside the qualified GetFEM/PETSc Dev Container. All evidence
is saved under a **fresh** ``sandbox/outputs/v132-local-*/`` directory.

Published examples under ``examples/published/`` are unchanged. GitHub
Actions, release tags and image publication are deferred to the final
qualified release candidate.
