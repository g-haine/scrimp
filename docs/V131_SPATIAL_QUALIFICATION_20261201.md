# v1.3.1 corrected nonlinear dt mass — 2-D viscous rotating SWE spatial review

**Native execution:** 2026-12-01; **status: PASS for a bounded *two-mesh robustness comparison*, NOT proof of a spatial convergence rate**.
Scientific continuation of [issue #34](https://github.com/g-haine/scrimp/issues/34), [draft PR #33](https://github.com/g-haine/scrimp/pull/33).

## Sources and strict comparability

- Existing corrected reference, `mesh=0.25`, `partial_mass_dynamics_mpi1_review.zip`: SHA-256 `f639add97a4b0368e1c243f705267332a2c494afd1081f9375d3c58bf6a78654`.
- **New** corrected simulation, `mesh=0.20`, `partial_mass_spatial_h020_mpi1.zip`: SHA-256 `7e21b48e43542b7989b6c80fded32333116b6fa6999426d2750aa7ad2aa55667` (115 entries, ZIP CRC PASS).
- Both runs use *identical* research driver SHA-256 `ee5a26a8c789e4aafa5c39bce6f9c7f140652ab5cf75762dadaa1583ae9cbe9a`; only driver **`mesh`** and **`output`** parameters differ.
- New-run source manifest: `SCRIMP_SOURCE_COMMIT=ef7cad6fd862f9b48e65eeef86cd3b2132811584`; unchanged core referenced as `2845ebd68535e712504f4b3d414e1911d664a389`. Experimental source imported as `/scrimp-experimental/scrimp/__init__.py`. Numerical dependencies use immutable published tag `ghcr.io/g-haine/scrimp:1.3.0` (image ID/digest `sha256:737f58f12475723c0924f25528a0794a767fe6051dbecbd80a194d3b15eb3f01`).
- Domain: radius-1 quadratic curved disk; CG2 h/p; rho=1, g=0.1, mu=1e-3; same tangential forcing and normal feedback (gamma=0 open, 0.25 closed), CN `dt=dt_save=0.01`, `T=12`. All 4 cases: **1,200 accepted steps, 0 rejected / 0 SNES failures, 1,201 genuine saved states at bitwise identical physical times**.
- Discrete disk areas: `A_0.25=3.1415734901676124`, `A_0.20=3.141584061402096`, relative area change **`3.364949e-6`**. Compare area-normalized observables, not raw masses without recognizing geometry differences.

## Native GetFEM integral observables at T=12

| Quantity | Open, h=.25 | Open, h=.20 | Closed, h=.25 | Closed, h=.20 |
|---|---:|---:|---:|---:|
| Hamiltonian H | 3.929481843302 | 3.929477144816 | 2.835628724846 | 2.835612147315 |
| Lyapunov L | 0.159593655101 | 0.159576271133 | 0.010661375047 | 0.010604534190 |
| Kinetic energy K | 0.002514452794 | 0.002496607685 | 0.000995623857 | 0.000936861174 |
| Mean h | 5.000000000000 | 5.000000000000 | 4.248051301871 | 4.248075777943 |
| Integrated viscous loss | 0.047943695666 | 0.051113127580 | 0.045780940893 | 0.048623080525 |
| Cumulative outflow mass | ~0 | ~0 | 2.362302136039 | 2.362233192143 |

Final kinetic sensitivity: **−0.710% open**, **−5.902% closed**. Integrated viscous dissipation increases **+6.611% open / +6.208% closed**. These quantities are not spatially converged on the available evidence.

**Crucial transient warning:** at physical time **t=0.97**, before the normal-feedback stage, `K(h=.20)` is **15.8577% lower** than `K(h=.25)`, with a full time-series maximum absolute discrepancy `0.00235748193671` at that time. A small final H change does NOT imply spatially converged velocity transients.

## Conservation diagnostics under spatial refinement

| Max absolute defect | Open h=.25 | Open h=.20 | Closed h=.25 | Closed h=.20 |
|---|---:|---:|---:|---:|
| Energy balance residual | 1.15047409661e-7 | **1.07978108725e-7** | 1.81203613359e-6 | **1.84010611104e-6** |
| Mass balance residual | 7.9936057773e-14 | **9.41469124882e-14** | 1.55455039952e-7 | **1.56187901279e-7** |
| Max energy defect / H(0), h=.20 | — | **2.74964748e-8** | — | **4.68580455e-7** |
| Max energy defect / physical exchanges, h=.20 | — | **1.75585762e-6** | — | **1.68605478e-6** |

Independent archive-only readback of *all 1,201 states* verifies the reported
`H=kinetic+potential`,
`energy_balance = H(t)-H(0) -(supplied-dissipated)`, and
`mass_balance = mass(t)-mass(0)+cumulative_outflow`,
without interpolation or sampling substitution (roundoff below ~5e-14).
Neither conservation defect decreases monotonically in all cases under
spatial refinement, but both retain their very small scale after
the nonlinear-mass correction.

Controlled closed-loop mean-height error changes only `2.44760717e-5`
at T=12; closed L decreases by `0.53315%` on the refined mesh.
Thus the **short/medium-time level-regulation conclusion remains
robust** at these two mesh sizes. No claim is made of independent
kinetic damping without drainage.

## Gate disposition

**PASS (bounded):** native two-level sensitivity check (MPI1),
consistent physical inputs, non-vacuous genuine trajectories, reliable
source provenance, very small energy and mass accounting defects, and
robust **integral** level-regulation conclusion.

**NOT proven / not blocking a focused bugfix patch release by themselves:**
numerical spatial convergence order, physical FE-L2 field error between
incompatible meshes, pointwise positivity (CG2 coefficient lower bound is
not such a proof), a full MPI2 viscous trajectory, exact CN energy
conservation, asymptotic stabilisation without mass outflow.
Quantitative local velocity/vorticity or viscous-dissipation claims
need further spatial testing (prefer a third mesh, e.g. h=.16).

The **patch-release gate** for this spatial *sanity comparison* is
completed, **but** PR #33 still must merge without conflicts, pass
the integration CI, and go through final v1.3.1 wheel, Docker and
standalone-project clean-host acceptance prior to a public tag.
