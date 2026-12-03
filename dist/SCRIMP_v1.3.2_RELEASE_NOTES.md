# SCRIMP v1.3.2 — release notes (DRAFT — NOT RELEASED)

> Do not publish or tag until local and final remote acceptance gates pass.

## Planned improvements

- Extend the existing default `algebraic` consistent initializer from
  supported linear DAEs to qualified nonlinear real semi-explicit DAEs,
  preserving prescribed differential initial data exactly.
- Prefer exact symbolic GetFEM mass residual/Jacobian assembly for
  eligible selective nonlinear mass bricks. Keep conservative fallback
  for unsupported weak forms and an explicit switch to the old pathway.
- Remove per-row Python PETSc sparse column masking in favor of batched
  CSR insertion; preserve the `dt_variables` physical semantics.
- Preserve the stable public API, linear/MPI solver paths and all
  published examples.

## Known limits (must appear in published notes)

- Nonlinear/index-reduced initialization is **not universal**;
  higher-index, incompatible and unsupported cases are rejected.
- Exact weak mass assembly covers a **qualified subset** of GetFEM
  weak forms. General forms still use the old finite-difference path.
- The energy-balance issue of the separately maintained fluid/tank
  research is not part of this release.

## Acceptance checklist (all must be supported by evidence)

- [ ] Quick local tests, negative paths and source isolation.
- [ ] Full local canonical examples and output verification.
- [ ] GetFEM/PETSc MPI 1/2/4 parity and nonlinear DAE feasibility.
- [ ] Residual/Jacobian identity and end-to-end dynamics, benchmark
      with comparable numerical inputs and peak-memory measurements.
- [ ] #6 and #28: mark closed only if their full acceptance scope
      genuinely passes; otherwise document outstanding gates.
- [ ] #39: default exact mass pathway documented, fallbacks and
      compatibility verified; close only if acceptance is complete.
- [ ] Docs HTML / LaTeX / PDF and package wheel/sdist gates pass.
- [ ] Final GitHub Actions release-candidate checks pass.
- [ ] Tag and publish official v1.3.2 with qualified distribution.

**Issue #38 remains open, exclusively on the research branch.**
