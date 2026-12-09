# P1 — Code audit: translating/yawing fluid + rigid tank

> **Terminology erratum (9 December 2026).** This is an immutable
> historical engineering audit; the labels `direct/PFEM`,
> `PFEM port`, `--compare-pfem`, archived `pfem/` paths and
> `PASS_PFEM_DIRECT_PARITY_AND_WALL_DIAGNOSTICS` are reproduced
> verbatim as original evidence. **PFEM is the Partitioned Finite
> Element Method**, the mixed finite-element discretization used
> by **both** variants. The actual choice is between a
> **direct weak viscosity term** and an **explicit algebraic
> resistive port** `(f_r,e_r)`. New names are
> `direct`/`resistive_port`,
> `--compare-viscosity-forms` and
> `PASS_VISCOUS_FORMULATION_PARITY_AND_WALL_DIAGNOSTICS`.
> Old command/path/report spellings remain accepted by the
> current research branch. See `README_swe_moving_tank.md`
> for current terminology and compatibility behavior.

**Date:** 2026-12-09  
**Branch:** `research/sloshing-tank`  
**Scope:** `sandbox/swe_moving_tank_scrimp.py` **only** (3,479 lines; 189,448 bytes, 58 top-level classes/functions).  
**Qualified baseline:** SHA-256 `a25252fc67e55b3d85c71a8989ca85e363f3677f831e5bd91c1c5b16997fe011`; Git blob `ec108cb07f66c8df0dd6731ad3769135e3e81f7b`.  
**Scope restriction:** fluid + translating/yawing rigid tank; **no beam discretization or beam coupling**. Research only; no changes to SCRIMP library, `master`, production examples or published sources.

## Executive outcome

The existing source **compiles and passes** `--self-test` in a solver-free environment. The exact qualified source SHA is reproduced by the uploaded `weak_moments_v055.zip` native report. Native direct/PFEM solves independently completed 20 accepted BDF steps each; no Newton failures. This is a **maintainability and regression-risk audit**, not a finding that the current physical model is invalid.

**No physical or numerical source change is made by this audit.** Store old source/results as an immutable control before refactoring. Run Git on the **host checkout**; the Docker image mounted at `/work` is used for Python/GetFEM/PETSc and does not have Git.

## Existing numerical fingerprint (native archived reference)

| Check, `weak_moments_v055.zip` | Direct | Explicit PFEM |
|---|---:|---:|
| Saved states | 21 | 21 |
| End time | 0.04 s | 0.04 s |
| Max relative wall speed | 7.734e-17 m/s | 2.536e-17 m/s |
| Max relative mass drift | 9.033e-16 | 9.033e-16 |
| Max weak constant residual, BDF2 **after startup** | 2.7112e-10 N | 2.9298e-10 N |
| Max weak linear residual, BDF2 **after startup** | 1.0513e-11 N m | 1.1441e-11 N m |
| Max reconstructed Hamiltonian-power residual **after startup** | 3.4917e-9 W | 4.7232e-9 W |
| Final accepted-state trapezoidal energy ledger | -1.0688466554e-3 J | -1.0688466518e-3 J |

Other established parity observations: max FE area coefficient mismatch 2.22e-15, longitudinal coefficient mismatch 4.94e-12; max port dissipation-identity mismatch 1.39e-16 W. **Do not** mislabel the accepted-node candidate derivative as PETSc's actual BDF stage rate, or the end-face stress proxy as a complete physical wall reaction.

## Source responsibility map

| Existing functions / lines | Current responsibility | Audit interpretation |
|---|---|---|
| `Physics` (193–221), `full_energy_and_efforts` (258–358), `self_test` (361–437) | physical data, Hamiltonian, analytic controls | Keep numerical conventions as invariants |
| `create_scrimp_system` (500–806; 307 lines) | GetFEM domain, all state/port/FE/brick definitions, wall constraints, initial conditions, PETSc scheme | **High refactor risk**; do last and in small mechanical extractions |
| `sample_solution` (835–1018; 184 lines) | Iterate accepted native FE states, interpolate for visuals, compute FE-integrated quantities | Mixed responsibilities; protect FE-vs-sampled distinction |
| `export_report` (1029–1240; 212 lines) | Derived ledgers, NPZ/CSV/JSON, 3 figures and console summary | Good candidate for pure post-processing and IO extraction |
| `native_energy_and_walls` (1485–1699; 215 lines) | State replay, native wall traces, explicit port rates, two weak test moments and time-matched BDF efforts | **Highest scientific regression risk**, especially co-state/time alignment |
| `evaluate_gate` (1766–1783) & `run_unified` (2355–2441) | Formal pass/fail criteria, two independent runs, reports, media | Separate formal acceptance gates from informational diagnostics |
| `run_temporal_study` (2660–2707) | Run child processes using same source; collect three levels | Keep same-source orchestration and exact final-time alignment |
| `analyze_existing_time_study` (2767–2894) & `analyze_existing_mechanical_exchange` (3081–3214) | Offline analyses of **existing** native results | No solver dependence; good tests of input/output contracts |
| `unified_self_test` (3216–3397) & `main` (3400–3475) | Numerical regression checks, CLI | Must preserve users' exact CLI and file layouts |

## Findings with severity and recommended treatment

**F01 — High: new weak diagnostics are not formal pass/fail gates.**  
`summarise_series()` (1702–1757) saves the two post-startup weak residual maxima and the BDF power candidate, and `run_unified()` prints them. However `evaluate_gate()` (1766–1783) tests field/scalar parity, mass, wall velocity/power, nonnegative dissipation, and port-identity parity, **not** weak residual magnitude or reconstructed power. Thus `PASS_PFEM_DIRECT_PARITY_AND_WALL_DIAGNOSTICS` does **not** mean every informational diagnostic passed an explicit threshold. The archived actual values were manually reviewed and are small. **Action:** document exact current semantics, design separate opt-in (or carefully qualified) weak/power gates, avoid silently changing the meaning of the existing PASS status during behavior-preserving P1.

**F02 — High: stateful native diagnostic is fragile under extraction.**  
`native_energy_and_walls()` (1485–1699) first replays each saved GetFEM state and captures its FE coefficients/efforts. Its local `volume()` integration helper is **declared inside that first iteration** and later reused by the second BDF-derivative loop (around lines 1515 and 1594). Python closure binding makes this currently work with the shared mutable `model`, but moving code between functions could change which GetFEM state is integrated. Earlier v0.4/v0.5 errors already established the danger of time-mismatched `e_h` and bare undefined coefficient references. **Action:** extract a clearly scoped native integration helper and keep explicit time-index/co-state identity checks; requalify natively after the extraction.

**F03 — Medium: reporting and plotting are coupled.**  
`export_report()` computes ledgers, serializes files, renders three Matplotlib plots and prints scientific interpretation. `generate_media()` (2329–2352) groups the entire PNG path into one `try` block, so one plot exception prevents later PNG generation while the numerical solve may still pass. **Action:** separate pure reductions, serialization, independent plots and the final human-readable summary, preserving output keys, units, filenames and order.

**F04 — Medium: analytic self-tests are partly structural/fragile.**  
`unified_self_test()` relies heavily on `assert` (not executed with Python `-O`) and inspects the AST/bytecode of `native_energy_and_walls` to enforce one specific source expression. The latter caught a real past typo, but a safe refactor can break it without changing behavior. **Action:** preserve the existing check until a more semantic test with a time-dependent FE mock or native golden output replaces it. Use explicit exceptions for essential runtime validation.

**F05 — Medium: one optional legacy import violates the fully standalone claim.**  
`sample_solution()` (around 853) imports `tank_weak_eh.NativeWeakEHProbe` when `--weak-eh-audit` is requested. Standard native PFEM/diagnostic paths are single-file; **the optional weak-effort path is not**. **Action:** either clearly document that exception indefinitely or integrate its tested implementation later, only with validation. Do not silently drop a CLI option.

**F06 — Medium: error/report lifecycle deserves isolation.**  
`run_unified()` and `run_temporal_study()` use `except BaseException` to write partial failure reports and catch interruption as well as ordinary exceptions. Outputs deliberately refuse destructive overwrite: this is a **good safety property to retain**. **Action:** ensure that failure status and traceback survive partial runs, consider distinguishing `KeyboardInterrupt` from genuine solver failure only after tests.

**F07 — Low: stale commentary obscures scientific limits.**  
The 170-line module docstring still says the new weak tests require native validation, describes the beam as a possible open implementation decision, and includes a version-by-version diagnostic history. `export_report()` still says spatial/temporal convergence is pending despite completed preliminary campaigns, and mentions a CN-only caveat for BDF outputs. **Action:** edit explanatory text in a separate documentation-only commit, retaining all caveats about *actual* PETSc stage power, complete wall forces, sampled depth minima, fixed-space convergence and the unimplemented beam.

**F08 — Low: overlapping small adapters and styles.**  
`real_scalar` wraps `scalar_real`, while `real_vec` wraps `real_vector` with a flattening contract. JSON/CSV/plotting imports and formatting are dispersed. **Action:** group related helpers without deleting interface aliases before usage/tests are mapped.

## Non-regression contract for P1

1. **Keep the same public CLI** (all existing options, defaults, alias flags, failure modes), output folder structure, numerical schemes and parameter presets. Keep `--overwrite` refusing destructive reuse.
2. **Do not edit numerical GetFEM brick expressions or the PETSc solver settings** during initial cleanup. In particular preserve selective weighted mass `alpha_h*d_t(alpha_u)`, state-dependent coupled inertia, angular effort, exactly signed weak wall multipliers, PFEM DG1 `(f_r,e_r)`, and no separately added viscous normal boundary flux.
3. **Preserve provenance:** every new run records its own `source.sha256`. That SHA will intentionally change when source documentation/refactors change; compare physical/diagnostic quantities against the pinned *baseline*, never require the new SHA to equal the old one.
4. **Solver-free gate:** `python -m py_compile sandbox/swe_moving_tank_scrimp.py`; `python sandbox/swe_moving_tank_scrimp.py --self-test`; `--help`. These tests do **not** qualify GetFEM/PETSc.
5. **Native gate after each functional extraction:** two independent serial BDF runs with `--compare-pfem --wall-audit --no-gifs --scheme bdf --mesh-size 0.1 --degree-h 2 --degree-u 2 --quadrature-order 9 --nu 0.001 --dt 0.002 --final-time 0.04`, **to a fresh output directory**. Require both successful initializers, all accepted steps, zero solver failures, existing direct/PFEM gates, and review the two weak tests/power/energy results against the reference data above.
6. **Optional wider gate:** rerun the three-level time study only when changing time-study aggregation, time-series extraction, or numerical reconstruction. Keep native spatial and sampled visualization quantities distinctly labeled; do not infer a theorem from three refinement levels.
7. **Only one research branch:** `research/sloshing-tank`. Keep Docker as an execution environment mounted at `/work`; use Git in the **host checkout**, not inside Docker. Keep logs/NPZ/PNG/GIF/HTML in ignored outputs, not Git.
8. **No beam work:** exclude beam FE, coupled beam equations and any beam-related code paths from P1–P3.

## Recommended sequence (small, reviewable commits)

- **P1-A (first):** simplify obsolete comments/module docstring and factor pure formatting/output code (without touching GetFEM or the model); run solver-free tests.
- **P1-B:** separate analytical reductions from `export_report()` and standardize media error isolation; compare saved-output schemas and figure lists, then native smoke.
- **P1-C:** extract small state-snapshot/volume/quadrature helpers from `native_energy_and_walls()`, enforcing time-matching and weak-moment sign tests; perform the full native 20-step direct/PFEM comparison.
- **P1-D (last):** reorganize `create_scrimp_system()` into explicit model/domain, states/FEM, bricks, boundary controls, initialization and TS-option blocks; no brick text/argument changes; repeat native qualification.
- **P2/P3 later:** define demonstrable semi-discrete pH power identity for fluid+tank, then build a longer physical simulation and independent convergence evidence. **P4/P5 (beam) excluded.**

## P1-A completed — documentation and HTML rendering (9 December 2026)

- **Commit scope:** one canonical Python file plus audit/README documentation on `research/sloshing-tank`. No GetFEM brick, physics state, solver parameter, source data or other branch edited.
- The module docstring is condensed and scientifically updated: the three-level time study and the two native weak momentum tests are now correctly described as **performed**; the beam is definitively out of the code scope; the exploratory aircraft preset is not called validated. Optional `--weak-eh-audit` dependency is disclosed.
- The old `create_html_overview()` now writes the output of a new **pure** `render_html_overview()`. HTML labels, asset order, escaping, filenames and output markup are unchanged.
- The offline `--self-test` includes a **golden SHA-256** check on HTML with escaping and both PNG/GIF references. This explicitly guards the user-visible report layout against accidental changes.
- Source-only structural comparison: **every original function/class AST remains unchanged** except `create_html_overview` (presentation extraction) and `unified_self_test` (added regression fixture).
- **Native-data export regression:** replayed the saved `fields.npz` and parameters from **both** `direct/` and `pfem/` in `weak_moments_v055.zip` through the old/new `export_report`. `summary.txt`, CSV, JSON, compressed NPZ and all three PNGs matched **byte-for-byte** in each variant. HTML generated from the archived native comparison report also matched byte-for-byte.
- `py_compile` and `--self-test` PASS locally (no GetFEM/PETSc in the authoring environment). **A new native solve has not yet been executed for P1-A.** The physics-qualified SHA-256 below remains the *baseline*, not the hash of the P1-A source.
- New P1-A source SHA-256: `39fb7af4f9386b203ac13e690c1b09595d2dfca6049396b807a8cce1a49777d1`; Git blob `6d34de6c4a0c8dbd426efd989b4b34f108a60e66`.
- **P1-B next:** isolate pure reductions, serialization and plotting inside `export_report()` with the same bytewise fixture, then run a native direct/PFEM comparison before accepting numerically sensitive refactoring.

**Behavioral scope:** command-line options/defaults, existing report/output schemas and the numerical code are unchanged. `--help` necessarily displays the revised shorter module description; no flags or defaults were changed. Do not equate this local regression with a new native qualification.

**Status:** audit and first presentation-only refactoring completed; numerical source code unchanged, native requalification of the new source still pending.

## P1-B completed — budget, serialization, plots and summary (9 December 2026)

- **Scope:** only `export_report()` has changed among the 59 pre-existing top-level function/class ASTs; it now orchestrates `compute_report_budget()`, `write_report_data()`, `plot_report_figures()`, and `write_report_summary()`. The `ReportBudget` frozen dataclass groups accepted-state arrays, their scaling factors and the diagnostic dictionary.
- **No numerical change:** Hamiltonian/power/mass formulas are textually unchanged; execution order and `export_report` signature are preserved. No SCRIMP/GetFEM model assembly, solver, time-matching, wall or resistive-port code is touched. Existing error propagation remains unchanged; individual plot-failure isolation is explicitly *not* bundled into this refactor.
- **Solver-free regression:** `py_compile` and `--self-test` PASS. Both native `direct/` and `pfem/` saved datasets from `weak_moments_v055.zip` are replayed through P1-A and P1-B exporters: `parameters.json`, `run_configuration.json`, `metrics.json`, `fields.npz`, `timeseries.csv`, `summary.txt` and all three PNGs are **byte-for-byte identical** in both formulations. The archived comparison HTML also matches byte-for-byte.
- **Optional output branches:** the optional `weak_eh_audit.csv` path and `equilibrium=True` centrifugal reference curve were independently exercised for both formulations; all ten files per formulation are byte-identical. `--help` matches P1-A after normalizing the script filename.
- **New source SHA-256:** `e3a73b98fad2d15a9f0f184de041646bf71994dacfd97df877fb46907813a796`; Git blob `a6ed2d53c89fa0c8a1a9ca2a559840750ceeca4d`. The P1-A and original native SHA values remain historical provenance, not current hashes.
- **Native GetFEM/PETSc gate:** NOT YET RUN on P1-B. Before proceeding to stateful `native_energy_and_walls()` (P1-C), run the short 20-step BDF direct/PFEM comparison from this **new** source in a fresh Docker output directory and review the two weak tests, the reconstructed power, mass and wall residuals. Use `--no-gifs` for the qualification.

**Status:** P1-A and P1-B solver-free regression PASS; native qualification of the refactored source pending. Beam work remains out of scope.

## Native P1-B qualification and P1-C initial extraction (9 December 2026)

### P1-B native result: confirmed, byte-for-byte

The user's `p1b_qualification.zip` was compared with the
`weak_moments_v055.zip` original native archive. Among 34 shared files,
**31 are byte-for-byte identical**: both `fields.npz` data sets, CSV/JSON
numerical outputs and diagnostics, all 14 PNGs, and `index.html`.
The only differing shared files are `report.json` (source SHA and output
directory) and the two SCRIMP logs (timestamps, wall-clock timings, paths).
The old archive additionally has `console.log`; the new ZIP does not.
No mathematical metric, FE trajectory, or scalar parity value changed.

P1-B source SHA: `e3a73b98fad2d15a9f0f184de041646bf71994dacfd97df877fb46907813a796`.
Both serial direct/PFEM initializers PASS, 20 accepted BDF steps each,
0 rejected steps and 0 nonlinear solver failures. Post-startup maximum
signed weak test residuals are 2.7112029288e-10 / 2.9297864135e-10 N
and 1.0512923865e-11 / 1.1441292358e-11 N m (direct/PFEM);
post-startup BDF power candidates and energy ledger values are
identical to the previous native archive. This is native evidence
for **P1-A plus P1-B**, limited to the tested serial reference.

### P1-C first substep: FE snapshot and current-state volume helper

- The accepted native snapshot is extracted as `native_fe_state_snapshot(model)`,
  preserving variable lookup order, copying coefficients, and keeping
  `e_h` and `e_u` tied to the same accepted-state index as the BDF rates.
- `native_current_volume(getfem, integration_method, model, expression)`
  now encapsulates the same `gf.asm('generic', im, 0, expression, 1, model)`
  call. A local `volume()` binds to the *current mutable model*, and is
  declared before both time loops: it no longer depends on running the first
  loop to define the name used in the second.
- **No GetFEM brick, expression, wall term, PETSc option, CLI, result key,
  output schema, numerical quadrature or solver code is modified.**
- AST diff: just `native_energy_and_walls` and `unified_self_test` among
  pre-existing routines; two explicit small helpers added.
- `py_compile`, `--self-test` and `--help` PASS.
  New tests use a mutable GetFEM double to verify current-state integral
  semantics and that stored FE/co-state snapshots do not alias live storage.
- A separate solver-free differential test with a mock GetFEM model compares
  **all row values exactly** for four time nodes: direct/PFEM x BDF/CN.
  The historical `export_report` results replayed from both native
  `fields.npz` sets are also **byte-identical**, including numerical data,
  summaries and all three PNGs.
- P1-C source SHA-256:
  `042ece6c1217b3c5f36c9826c914a47c8acddebad2cf29538ad5286062740d5b`;
  Git blob `fe2ff98d032cba59d18982a49fe6c4444f0c86e6`.

**P1-C native status: PENDING.** The in-process GetFEM state and assembly
must be tested inside the user's Docker with a new direct/PFEM BDF pilot.
Do not declare P1-C native-qualified until it matches the P1-B numerical
golden outputs. The mock-model test is only a structural safeguard.

## P1-C1 native qualification; P1-C2 boundary trace extraction (9 December 2026)

### P1-C1 — native reference confirmed

The user provided `p1c_qualification.zip` from the exact published P1-C1
SHA-256 `042ece6c1217b3c5f36c9826c914a47c8acddebad2cf29538ad5286062740d5b`.
Compared against the already-qualified `p1b_qualification.zip`:

- **31/34 shared files are byte-identical**: both `fields.npz` series,
  numerical CSV/JSON, 14 PNGs, and `index.html`.
- The three expected differing files are `report.json` (only source SHA and
  output directory) and the two SCRIMP runtime logs.
- Both direct and PFEM runs report
  `PASS_PFEM_DIRECT_PARITY_AND_WALL_DIAGNOSTICS`, with 21 saved states.
  After BDF startup: constant weak residual maxima 2.7112029288e-10 N
  (direct) / 2.9297864135e-10 N (PFEM); linear weak residual maxima
  1.0512923865e-11 / 1.1441292358e-11 N m. Energy-ledger and
  reconstructed-power diagnostics agree exactly with P1-B.

**P1-C1 is now native-qualified for the fixed 20-step BDF reference.**

### P1-C2 — isolate native boundary traces (offline only)

The `append_native_wall_diagnostics()` helper is a literal extraction
of the two-end one-sided FE trace loop and its signed multipliers,
hydrostatic/viscous proxies, and relative boundary power accounting.
The caller `native_energy_and_walls()` passes its current GetFEM model
and explicitly time-matched saved coefficients. It retains the same
state restoration, trace calls, region numbering, sign conventions,
dictionary insertion order, and output schema. **No new physical
wall reaction or flux boundary model has been introduced.**

- Existing function AST changes: **only `native_energy_and_walls`**;
  a single helper is added. `create_scrimp_system`, `evaluate_gate`,
  the BDF-rate/energy reconstruction and the complete library remain untouched.
- `py_compile` and `--self-test` PASS.
- Mock GetFEM differential runs against the P1-C1 source give
  **exact matching** native row keys and values for direct/PFEM and
  BDF/CN (four state nodes per configuration; 34–69 diagnostics).
- Replayed archived `weak_moments_v055` fields via both versions of
  `export_report`: direct and PFEM CSV/JSON/NPZ/PNG/TXT files remain
  byte-for-byte identical. The CLI options/descriptions are unchanged;
  `argparse` wrapping differs only with the temporary source basename.
- P1-C2 SHA-256:
  `65be84675567b1845b2d8147bf3e9260cca9bd897951aa3719c7275f2e3bc104`
  (Git blob `df6967339d0cd89f6f30454b82c23b18bbf7f631`).
- **Native GetFEM/PETSc P1-C2: PENDING.** Repeat the fixed 20-step
  direct/PFEM reference in a fresh output directory and compare
  to `p1c_qualification.zip`; do not classify a mock test as a
  solver qualification.

No beam tasks are included in P1-C2.

## P1-C2 native qualification and P1-C3 BDF power extraction (9 December 2026)

### P1-C2 native result — qualified

The user supplied `p1c2_qualification.zip` generated from precisely
`65be84675567b1845b2d8147bf3e9260cca9bd897951aa3719c7275f2e3bc104`.
Compared with `p1c_qualification.zip`, **31 of 34 files are
byte-for-byte identical**. Unchanged files include both
`fields.npz` series, weak-momentum CSVs, numerical JSON/metrics,
all 14 PNGs, and `index.html`. The two `scrimp.log` files
contain timing/path differences; `report.json` differs only in the
source SHA-256 and output directory. Both solutions complete 20 BDF
steps without solver failures. P1-C2 preserves the exact P1-C1
post-startup weak residual and power values.

**P1-C2 native reference: PASS**, subject to the same fixed short serial
scenario and the known limitations of reconstructed accepted-state BDF
diagnostics (not the PETSc internal TS-stage derivatives).

### P1-C3 prepared — saved-state BDF power diagnostic extraction

The existing accepted-node FE Hamiltonian pairing, scalar generalized
power, target port power, sampled-energy BDF derivative and chain-rule
defect have been moved *verbatim in arithmetic and order of calls* from
`native_energy_and_walls()` into
`append_native_bdf_power_diagnostics()`. The original function
restores the saved state, checks time-matched `e_h` and `e_u`,
computes both weak momentum tests, then calls the new helper on the
**same active GetFEM model**. It preserves all output field names,
the two-pass state replay and the BE-candidate/BDF2 provenance
distinction. The change is only in Python function ownership and
explicit parameter passing; no GetFEM brick or solver logic changes.

- Source AST: only pre-existing `native_energy_and_walls` changes;
  one function is newly added. The existing AST guard requiring
  `integrated_alpha_eh_x(..., eh_now,...)` remains in the caller
  and passes.
- `py_compile` and full `--self-test` PASS offline.
- Differential replay using a mutable mock GetFEM compares
  **every diagnostic value exactly** between P1-C2 and P1-C3:
  direct/PFEM x BDF/CN, four saved times each.
- Both archived native direct/PFEM field sets were replayed with
  `export_report`; CSV, JSON, NPZ, TXT and PNG outputs remain
  byte-identical.
- P1-C3 source SHA-256:
  `9b3f53907ccc0edf73a130cd18da6c5a7af419aa68c88bcde6658433779fd0a8`.
  Git blob: `21cd87d091fb60226df2ee849880b6d9733cc352`.

**P1-C3 native gate: PENDING.** Repeat the fixed 20-step direct/PFEM
BDF qualification with a fresh output directory and compare its output
to `p1c2_qualification.zip`. Do not present differential mock testing
as a genuine GetFEM/PETSc solve. Beam work is entirely excluded.

## P1-C3 native gate PASS; P1-C4 weak-momentum extraction (9 December 2026)

### P1-C3 — native qualification

The user supplied `p1c3_qualification.zip` from source SHA-256
`9b3f53907ccc0edf73a130cd18da6c5a7af419aa68c88bcde6658433779fd0a8`.
Comparison against `p1c2_qualification.zip` gives **31/34 files
identical byte-for-byte**: trajectories, weak-momentum and power CSVs,
numerical summaries, all 14 PNGs and HTML. The remaining files are
`report.json` (only source SHA and output directory changed) and two
SCRIMP runtime logs. Both systems have 20 accepted BDF steps, 0
rejections and 0 Newton failures (direct 178 DOFs, PFEM 258 DOFs).

After startup, maximum weak residuals remain
`2.7112029288e-10 / 2.9297864135e-10 N` (`phi=1`) and
`1.0512923865e-11 / 1.1441292358e-11 N m` (`phi=xi`);
power residual maxima are `3.4916770e-9 / 4.7231765e-9 W`
(direct/PFEM). **P1-C3 native gate PASS** for the fixed serial case.

### P1-C4 — isolating the two weak projections

The test-function `phi=1` and `phi=xi` diagnostic block is extracted
to `append_native_weak_momentum_diagnostics()`. The caller still
computes `mass_term=integrated_alpha_qdot(...)` and
`eh_term=integrated_alpha_eh_x(..., eh_now,...)` at the restored
time index; the existing structural co-state safeguard remains
in the caller. The helper receives the active GetFEM volume
integration closure and preserves each sign, weak effort and
viscosity contribution, BDF startup status, and output dictionary key.

- Git object SHA of the original 34-line block is
  `ea5cabddcb00d95361edcd0a65c8ed78bcf831c3`, identical
  between the latest GitHub P1-C3 source and the baseline used for
  local code transformation tests.
- A local transformed copy of that qualified baseline passes
  Python compilation and the full solver-free `--self-test`;
  AST comparison shows only the original `native_energy_and_walls`
  is altered, with one new helper. Pure helper fixture tests cover
  both viscosity choices and the two weak functions.
- This is **not** a fresh test on the complete P1-C4 GitHub file:
  the full `py_compile`, `--self-test` and GetFEM/PETSc native
  qualification must be run in the user's Docker.
- P1-C4 SHA-256:
  `56c6ff04ed4af3915db4e698fee34df109d2997bdab0cae68b2b90778760af83`;
  Git blob `32a905b6352f28e7abf28d913319a8b8f22cf149`.

No model, state, GetFEM brick, time-step scheme, physical wall-force
interpretation, data key or output schema was intentionally changed.
**P1-C4 status: published for qualification, NOT yet native-qualified.**

## P1-C4 native gate PASS; P1-D1 initial conditions and TS-option extraction (9 December 2026)

### P1-C4 — native numerical equality

The user-provided `p1c4_qualification.zip` was compared with the
already-qualified `p1c3_qualification.zip`. All 34 relative files are
present in both. **31/34 are byte-for-byte identical** (including
direct/PFEM `fields.npz`, native wall/power/weak test CSVs, numerical
JSON summaries, all 14 PNGs, and `index.html`). The three different
files are the two `scrimp.log` files and `report.json`, whose *only*
different JSON fields are `source.sha256` and
`configuration.output_dir`. The two native initializers pass;
20 accepted BDF steps per solve, no rejected steps or nonlinear
failures. The final accepted-state trapezoidal energy-ledger defect
is -1.0688466553997146e-3 J (direct) and -1.0688466517617206e-3 J
(PFEM). Weak residuals after startup are still 2.7112029288e-10 /
2.9297864135e-10 N (constant) and 1.0512923865e-11 /
1.1441292358e-11 N m (linear). **P1-C4: native PASS** on the
reference case. The P1-C refactor is complete.

### P1-D1 — model initialization and PETSc/DAE settings

`create_scrimp_system()` previously mixed physical initial conditions,
initial-momentum quadrature, solver tolerance dictionaries, MPI LU
selection and DAE initialization settings with the pH model bricks.
P1-D1 makes these responsibilities explicit with two same-file
helpers: `set_tank_initial_conditions(sys, cfg, equilibrium)` and
`set_tank_time_scheme(sys, MPI=..., final_time=..., dt=...,
algebraic_init=..., integrator=...)`.

This is a **literal code move**, preserving the order and parameter
values of every `set_initial_value`, `gf_model.set_variable` and
`set_time_scheme` call. In particular:
- Physical `Ptheta(0)` continues to use the 6001-point
  `physical_section` / `initial_global_momenta` quadrature.
- `ts_exact_final_time=matchstep`, fixed time step/adapt, all
  SNES/KSP tolerances, MPI-conditional `mumps`/`superlu`,
  algebraic/pseudo initialization and pseudo `init_step_dt=dt**2`
  are preserved.
- Domain, 1D Gauss quadrature, six pH states and costates, FEM
  degree checks, wall multipliers, viscous direct/PFEM bricks,
  physical macros and all core GetFEM/PETSc expressions are
  **unchanged**.

**Solver-free evidence on the exact Git-object source:**
- P1-D1 source SHA-256
  `94b8c0c02781a3957af01a0e64ac9c34c85ed0c9033b9a45eca1ee614e951f67`;
  Git blob `57410e128c8727ccd27b840e4a3344f7facc44f2`.
- `python -m py_compile`, `--self-test` PASS; `--help` is exactly
  unchanged when the same script basename is used.
- Source AST: among all pre-existing top-level functions/classes,
  **only `create_scrimp_system()` changed**; the two helpers are new.
- Differential replay using a recording SCRIMP double compares
  original and new initialization **exactly** for `equilibrium`
  false/true (eight ordered calls per case).
- Exact PETSc keyword-dictionary and call-order equality for all
  eight tested configurations: MPI ranks 1/2, CN/BDF, and
  algebraic/pseudo initialization. This is a mock of the builder
  interface, **not an MPI or PETSc native run**.

**P1-D1 native status: PENDING.** Repeat the fixed 20-step
direct/PFEM BDF case with the newly published file in a fresh output
directory. After that gate, consider extracting domain/state/FEM
registration, and only then the more delicate brick registration.
P4/P5 (beam) remain excluded.

## P1-D1 native gate PASS; P1-D2 domain and ports extraction (9 December 2026)

### P1-D1 — genuine native parity

The supplied `p1d1_qualification.zip` was compared with
`p1c4_qualification.zip`, using paths relative to each archive's
output directory. Both contain 34 files and **31/34 are byte-for-byte
identical**, including both `fields.npz` data sets, all numerical
CSV/JSON outputs, the weak and power diagnostics, 14 PNGs and HTML.
The two `scrimp.log` files differ in timestamps and wall-clock
durations; in `report.json`, **only** `source.sha256` and
`configuration.output_dir` differ. Both runs pass algebraic DAE
initialization and complete 20 accepted BDF steps with 0 rejected and
0 nonlinear solver failures. Direct: 60 nonlinear/68 linear iterations;
PFEM: 59 nonlinear/64 linear iterations. **P1-D1 native PASS** on the
serial fixed short reference, with no numerical output change.

### P1-D2 — model domain, FE and port registration extraction

P1-D2 introduces two same-file helpers:

- `set_tank_domain()`: creates the same SCRIMP `Interval`, output
  mesh path and optional `IM_GAUSS1D(q)` override **before brick
  assembly**, then attaches the domain to the same `DPHS`.
- `register_tank_states_ports()`: registers all six original pH
  state/co-state pairs, their field CG FE and independent lumped DOFs,
  the two algebraic tank speeds, both signed wall control ports and
  their FE, and the optional DG resistive port **in exactly the
  previous order**.

The original `create_scrimp_system()` now calls the two helpers
immediately after `set_output_name()` and before any macro/brick.
The source text of the macro dictionary, GetFEM brick expressions,
direct/PFEM selection, wall bricks, control values, initial states
and PETSc/DAE settings remains unchanged.

**Solver-free regression before publication:**

- New source SHA-256:
  `e560ac7135ce5aa22e717d9bbfa225ab20d05573da3cb646cf222760f85277ce`;
  Git blob `f0e47178e22781835aab48dfad7f54adfd590c2b`.
- Python compilation and full `--self-test` PASS; CLI `--help`
  is identical except for temporary test script basenames.
- Among original top-level function/class ASTs, **only
  `create_scrimp_system()` has changed**. Both new helpers are
  a literal move of existing blocks, not a reconstruction.
- **128 complete mock-model differential scenarios** reproduce the
  precise sequence and arguments of every SCRIMP/GetFEM factory,
  `DPHS` registration, mesh quadrature, port/FEM/state, macro,
  brick, wall control, initial condition, and PETSc time-scheme call.
  Scope: FE degree pairs (CG2/CG2 or CG2/CG1), Gauss order (5/9),
  equilibrium (yes/no), direct/PFEM, BDF/CN,
  algebraic/pseudo initialization and MPI ranks (1/2).
  The mock tests do **not** solve any native GetFEM/PETSc system.

**P1-D2 NATIVE QUALIFICATION PENDING.** Run the original 20-step
direct/PFEM BDF reference with the new source in a fresh directory
and compare to `p1d1_qualification.zip` before extracting any
GetFEM brick registration into P1-D3.

**Research scope:** only translating/yawing fluid plus rigid tank.
No beam discretization/coupling, no SCRIMP production changes and
no GitHub Actions needed.

## P1-D2 native gate PASS; P1-D3 macros and pH bricks extraction (9 December 2026)

### P1-D2 — native numerical equality

The user supplied `p1d2_qualification.zip` from source
SHA-256 `e560ac7135ce5aa22e717d9bbfa225ab20d05573da3cb646cf222760f85277ce`.
Compared with `p1d1_qualification.zip`, the archives contain 34
relative files each; **31 are byte-for-byte identical**. Both native
`fields.npz` data sets, all numerical CSV/JSON, the GetFEM weak and
power diagnostics, all 14 PNGs and HTML match exactly.
The only differing files are `direct/log/scrimp.log`,
`pfem/log/scrimp.log` (runtime timestamps/paths) and
`report.json`, with exactly two changed fields:
`source.sha256` and `configuration.output_dir`.
Both formulations complete 20 accepted BDF steps, 0 rejections,
0 Newton failures (60/68 nonlinear/linear iterations for direct;
59/64 for PFEM). The native post-startup constant weak residual maxima
remain 2.7112029288e-10 / 2.9297864135e-10 N and the linear maxima
1.0512923865e-11 / 1.1441292358e-11 N m (direct/PFEM).

**P1-D2 native PASS**, qualified for this serial fixed 20-step reference.

### P1-D3 — exact source-block move of macros and all pH bricks

The only remaining `create_scrimp_system()` assembly responsibilities
have been separated into **two same-file functions**:

- `register_tank_gf_macros(sys,cfg)`: the unchanged 15-line original
  macro block including physical parameters, coordinate and moving
  velocities, and the prescribed time-dependent force/torque.
- `register_tank_ph_bricks(sys,S,viscosity_form)`: the unchanged 128-line
  block holding all dynamic masses (including selective nonlinear
  `dt_variables=("alpha_u",)`), skew fluid interconnection,
  the **exclusive** direct/PFEM resistive choice, canonical mechanical
  interconnection, Hamiltonian efforts, global 2×2 inertia constraints,
  three wall bricks per end, ordered registration and prescribed U=0.

The original `create_scrimp_system()` now calls the two helpers in their
original locations. The single-file Python structure remains the same.
**No expression, sign, region, brick name, registration order, solver
parameter, state, FE degree, control, physics constant, model equation,
or output key was altered.**

**Solver-free evidence** (not a native SCRIMP solve):

- Exact P1-D3 source SHA-256:
  `d51ca9a09e4abe9196e9169b0c471a923d87afebe5232031cb5f2659520cd041`.
  Git blob `3906f4de8213f6cb07e5f5d5a70e2301f679778b`.
- `py_compile` and the complete `--self-test` PASS.
  `--help` matches P1-D2 after normalizing the script basename.
- All existing function/class ASTs except `create_scrimp_system()`
  are identical; precisely two pure extraction helpers were added.
- Complete SCRIMP/GetFEM model-construction mock event trace is
  **exactly identical in 128 scenarios** (viscosity direct/PFEM,
  CG2/CG2 or CG2/CG1, 1D Gauss 5/9, equilibrium on/off,
  BDF/CN, algebraic/pseudo initializer and MPI ranks 1/2). The
  differential trace covers macros, every brick type/expression,
  brick registration order, wall controls, initial conditions, and
  PETSc parameters.

**P1-D3 native gate: PENDING**. Run the fixed 20-step direct/PFEM BDF
reference from the newly published file in a fresh directory, then
compare the 34 outputs against `p1d2_qualification.zip`.
P1 cannot be declared completely native-qualified until this comparison
passes. This work concerns **fluid + translating/yawing rigid tank only**:
P4/P5 (beam FE and beam coupling) remain out of scope.

## P1 final native gate — P1-D3 fully qualified (9 December 2026)

The user's `p1d3_qualification.zip` and `p1d2_qualification.zip` were compared by all 34 relative archive paths. **31/34 are byte-for-byte identical** (two `fields.npz`, numerical CSV/JSON, 14 PNGs and HTML); only two solver logs and `report.json` differ, the latter exclusively in source SHA and output directory. Both direct/PFEM native runs completed 20 accepted BDF steps with 0 rejections and 0 Newton failures; every recorded weak/power value equals P1-D2 exactly. The P1-D3 source SHA-256 is `d51ca9a09e4abe9196e9169b0c471a923d87afebe5232031cb5f2659520cd041`.

**P1 closed/qualified** against the fixed native case (P1-A, P1-B, P1-C1/C2/C3/C4 and P1-D1/D2/D3), with no numerical output change. This does not mean arbitrary meshes, methods or MPI configurations have all passed native qualification. The next phase is the separate formal/numerical energy-structure audit in [`SWE_MOVING_TANK_P2_STRUCTURE.md`](SWE_MOVING_TANK_P2_STRUCTURE.md); the Python driver is unchanged.

## Three-file responsibility split — post-P1 source refactor (9 December 2026)

Following the user's decision to keep exactly **three active Python files**,
the historical single-file solver has been split into
`swe_moving_tank_scrimp.py` (simulation + saved native states),
`swe_moving_tank_tests.py` (offline tests + saved-output validation)
and `swe_moving_tank_media.py` (figures/GIF/HTML + read-only research
postprocessing). The original finite-element builder and all
port-Hamiltonian bricks, physical macros and PETSc time-step settings
are untouched.

New outputs include native `native_states.npz` holding accepted
`t` and full FE state vectors `z`. All previous `fields.npz`, CSV,
JSON, energy/wall diagnostics and parity checks are retained. The
new simulator does not create media; the media command rerenders from
`fields.npz` and `wall_energy_native.csv` without SCRIMP/GetFEM.

Source SHA-256: simulator
`39408db3744aac2ee0891d0cee5892296ada8605ca09a7c72d86e2fa8e54a9d1`,
tests `e91ead2a7207fe175aae0f4e4cb510dc7bb43dff9516933700e1cb3153599218`,
media `cd26eaafe5512fa4f79579aa8aa111d8cdc9292e8c3099d3dbeb8ae5a6b361cd`.

Offline tests: compile all three files; full analytic self-test PASS;
replayed CSV/JSON/NPZ exports byte-identical; archived 14 PNGs have
pixel-identical RGBA output (PNG bytes vary with Matplotlib version);
HTML byte-identical; 3 GIFs generated; archived three-level time-study
and mechanical-exchange analyses PASS without PETSc.

**Native gate PENDING:** a new short direct/PFEM run is required
before claiming the separated three-file simulator is native-qualified.
No changes to SCRIMP core or release branch. The P2 general structure
testing programme proposed earlier is not an active priority: SCRIMP
already implements the structured spatial discretization, and BDF
is known not to preserve the pH time structure. The next objective
is a robust physical fluid+tank simulation, not redundant verification
of SCRIMP's abstract spatial machinery.
