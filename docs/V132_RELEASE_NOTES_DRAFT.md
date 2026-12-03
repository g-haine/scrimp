# SCRIMP v1.3.2 — publication notes (draft; not published)

**Status:** source-only release preparation. The official image, immutable
OCI digest, final Git tag and artifacts must be verified before publication.

## Changes delivered within v1.3.2

- Default consistent `algebraic` DAE initialization now selects qualified
  dense or sparse index-reduced nonlinear backends, preserving prescribed
  differential initial states; unsupported higher-index cases fail clearly.
- For supported selective nonlinear weak time-mass bricks, default
  `SCRIMP_NONLINEAR_MASS_WEAK=auto` uses exact GetFEM mass action and
  nonlinear tangent rather than repeated matrix assembly and a
  finite-difference mass Hessian. Unsupported forms retain the historical
  matrix/FD fallback (`SCRIMP_NONLINEAR_MASS_WEAK=0` for A/B comparisons).
- Wheel/sdist package only `scrimp` subpackages, without tests, examples,
  research scripts or generated output data.
- The standalone Dev Container project selects the matching
  `ghcr.io/g-haine/scrimp:1.3.2` image after publication.
- Ongoing `sloshing_tank` research is excluded from release sources,
  image application paths and the intended public OCI layer history.

## Local evidence (3 December 2026)

- 32/32 full local qualification gates previously passed, including
  921 unit tests, 10 serial and three MPI2 examples, DAE MPI1/2/4,
  exact weak mass callbacks and physical compatibility checks.
- Exact native defaults and source-only packaging audited: wheel and
  source archive build/install/rebuild PASS.
- Source-isolated release candidate image (local research-derived base)
  validated in MPI2 with GetFEM 5.5, PETSc 3.26.1 complex, MUMPS, SLEPc.
  This **is not** proof of the final public clean-layer image.
- Issue #39 microbenchmarks (30 iterations, not full TS runtime):
  direct weak mass action was 6.6–6.8x faster in MPI1 and
  9.8–10.6x in MPI2 than matrix construction/action in tested cases.
  Whole-simulation speedups are **not** claimed.

## Boundaries

Issue #38 and sloshing-tank research remain exclusively on
`research/sloshing-tank`. Issues #6, #28 and #39 retain their
unresolved broader research/generalization scopes; do not close them
solely for the accepted bounded v1.3.2 results. The release does
not imply arbitrary higher-index DAE support or exact weak tangents for
all GetFEM expressions.

## Required publication gates

1. Build from the Git-tracked staged Docker context and the exact
   v1.3.1 official native base digest (see
   `docker/Dockerfile.v132-release`).
2. Verify the final **flattened**, source-scrubbed OCI image, exact source
   revision and native MPI1/2, plus independent user project outputs.
3. Build final wheel, sdist, HTML/PDF docs and version-matched user ZIP
   from the same commit, recording SHA256SUMS.
4. Push GHCR image, verify its digest from a fresh pull and only then
   make the matching GitHub Release public. The v1.3.1 publisher stays
   manual-only. No automatic release on ordinary branch pushes.
