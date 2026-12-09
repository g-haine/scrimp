# Issue #43 — experimental distributed PETSc/SLEPc rank-reduced initializer

> **Terminology correction, 9 December 2026:** PFEM is the
> **Partitioned Finite Element Method**, the mixed finite-element
> discretization of the port-Hamiltonian model used by **both**
> viscous representations. The historical phrase "PFEM viscosity"
> in the time-stamped evidence below was an incorrect shorthand for
> the **explicit resistive-port realization** `(f_r,e_r)`.
> `direct` is the alternative weak viscous-term realization.
> New driver CLI: `--viscosity-form direct|resistive_port`,
> `--compare-viscosity-forms`; old `pfem` / `--compare-pfem`
> accepted as aliases for reproducibility. New directories are
> `resistive_port/`, old `pfem/` is readable. Historical zip names,
> commit hashes, log lines and status strings remain unchanged.
> **No physical or numerical result changes due to this renaming.**

**Branch**: `research/sloshing-tank` only. **Release/master**: untouched.
**Status (9 Dec 2026)**: synthetic PETSc/SLEPc/MUMPS MPI1/2/4
PASS; the full physical 258-DOF **explicit resistive-port realization**
within PFEM passed MPI1/2/4 FE-state parity; direct and resistive-port
viscous weak representations passed the joint MPI1 native FE/wall
parity and BDF2 refined-startup tests. Generic initializer integration
in `master` remains deferred at the user's request.
The independently qualified serial reference remains available via
`SCRIMP_DAE_RANK_REDUCED_REFERENCE=1`; the old sparse KKT is still the default.

## Selection

```bash
SCRIMP_DAE_ALGEBRAIC_BACKEND=sparse \
SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED=1 \
python sandbox/swe_moving_tank_scrimp.py ...
```

Set `SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED=1` **only** for these research
qualifications. The two #43 reference/distributed flags are mutually
exclusive. Neither path activates automatically, and the algorithm imports
`slepc4py` only when explicitly selected. The CLI for the tank remains
the same, and no new physics-specific initializer is inserted.

## Construction and numerical acceptance

After the existing fixed-differential-data GetFEM projection, let
`d` and `a` denote global native differential/algebraic indices.
The same native `IFunction`, tangent, mass, and differentiated
algebraic RHS feed the new backend. It rejects nonzero algebraic mass
rows/columns through the pre-existing gate.

1. Extract the **distributed** PETSc sparse blocks `Jaa`, `Jda`,
   `Jad`, `Mdd` using index sets in native original order.
2. Run independent **SLEPc SVDs** on `Jaa` and its explicit sparse
   transpose. Collect at most `k_max+1` **smallest** singular
   directions, with `k_max=8` by default, requiring a resolved first
   nonzero singular value and a gap around a relative cutoff
   `1e-10 * ||Jaa||_F`. Raw CYCLIC zero-mode counts may differ;
   compare the dimensions of independently realified, operator-certified
   left/right nullspaces, not the raw counts.
   Verify `||Jaa V||`, `||Jaa^T W||`, and basis orthogonality using
   native PETSc matrix-vector products. **No dense global SVD**.
3. Build sparse native PETSc AIJ of dimension `nd+k` with
   `[Mdd, Jda V; W^T Jad, 0]` and RHS
   `[-Fd, -W^T partial_t F_a]` using original projected
   `augmented_rhs`. Null vectors remain distributed; the only
   replicated data are **k scalar KKT coefficients**, not FE arrays.
4. Factor with distributed PETSc/MUMPS. Check its *actual* reduced
   residual, not only the KSP convergence reason.
5. Reconstruct the reaction `V eta` and the differential rates.
   Determine the algebraic rates by distributed zero-start PETSc LSQR
   `Jaa adot = rhs_a - Jad xdot`, remove right-nullspace gauge
   components, and verify this original algebraic range equation.
6. Reconstruct the complete native-index `[zdot, reaction]`
   vector. The existing SCRIMP sparse backend then independently
   checks the **original (possibly singular) augmented KKT**,
   the true original nonlinear `IFunction`, differentiated constraints,
   bitwise preservation of prescribed differential initial data and
   GetFEM/PETSc rollback on rejection. No hidden relaxation,
   no pseudo-TS fallback, and no substitution for a physical TS solve.

**Fail closed** on unresolved SVD, nullity beyond the configured cap,
ambiguous rank cutoff, inconsistent left/right dimensions,
uncertified nullspace vectors, singular reduced KKT, impossible
algebraic-rate range, untrustworthy native residual or nonlinear
initial state. SLEPc options may be supplied through prefixes
`scrimp_dae_rank_right_` / `scrimp_dae_rank_left_`.
PETSc reduced-LU and algebraic-LSQR prefixes are
`scrimp_dae_rank_kkt_` / `scrimp_dae_rank_algebraic_`.

**Important limitation:** computing smallest singular values close
to zero can be difficult for iterative SLEPc SVD. This candidate
uses SLEPc 3.26.1 interfaces (`setOperator`, `setDimensions`,
`setWhichSingularTriplets`, `getSingularTriplet`).
It may reject an otherwise compatible DAE until its spectral
options and certificates are qualified. No claim is made that this
first candidate scales to all large FE meshes or that all index-2
systems are supported. The native gate below is **mandatory**.

## Qualification: local-only sequence

From `research/sloshing-tank` in Docker `/work`, with SCRIMP
imported from the checked-out source:

```bash
python -m py_compile \
  scrimp/utils/rank_reduced_distributed.py \
  scrimp/utils/sparse_index_reduced_dae.py \
  tests/test_rank_reduced_distributed.py
python tests/test_rank_reduced_distributed.py
```

**First validate the library and MPI layouts independently of the tank**
(the synthetic cases cover nullity 0, 1, 2 and a nonsymmetric
algebraic block):

```bash
mpiexec -n 1 python tests/test_rank_reduced_distributed.py --native-smoke
mpiexec -n 2 python tests/test_rank_reduced_distributed.py --native-smoke
mpiexec -n 4 python tests/test_rank_reduced_distributed.py --native-smoke
```

**Do not run the physical tank until these three synthetic native
gates pass.** Capture complete stdout and any Python tracebacks; do not
relax the SLEPc rank cutoff or KSP tolerances to force success.

If and only if those tests succeed, reproduce the known 658-DOF
inviscid four-step problem in a fresh output directory:

```bash
SCRIMP_DAE_ALGEBRAIC_BACKEND=sparse \
SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED=1 \
python sandbox/swe_moving_tank_scrimp.py \
  --viscosity-form direct --scheme bdf \
  --mesh-size 0.025 --degree-h 2 --degree-u 2 \
  --quadrature-order 9 --nu 0 \
  --dt 0.0005 --final-time 0.002 \
  --output-dir sandbox/outputs/swe_moving_tank/issue43_distributed_mpi1
```

Repeat under `mpiexec -n 2` and `-n 4` **only after**
MPI=1 validates the original KKT and IFunction. Compare all
accepted-state fields/physics with the serial v0.6.1 and new
unpatched serial reference. The serial algebraic gauge can differ;
compare gauge-invariant physical rates and residuals as primary
criteria. Also qualify inconsistent data, rollback, and unrelated
non-tank DAE models before changing defaults.

**Done locally (9 Dec 2026)**: 18/18 unit tests PASS, native synthetic SLEPc/MUMPS
nullity 0/1/2 tests PASS at MPI 1, 2 and 4 (all original KKT residuals
below 2.5e-15). **NOT DONE**: native distributed 658-DOF physical BDF,
physical MPI parity, negative physical/rollback gates, profiling, larger-mesh
qualification or proof that extracted nullspaces are complete in general.

The BDF startup step quality and the spin-from-rest / hold / relax
energy scenario are separate next phases after #43 is qualified.

## 9 December 2026 — first real MPI=1 native spectral failure and narrow fix

The native `mpiexec -n 1 ... --native-smoke` on commit `f51f8a1`
failed in the **first synthetic nullity=2 case**, inside
`_check_certificate()` with `Jaa rank ambiguous near cutoff`.
The original test matrix has the *exact* singular values (by NumPy)
`[3.0714859, 1.95345191, 0, 0]`, Frobenius norm
`3.640054944640259`, and the unchanged cutoff
`3.640054944640259e-10`. No KKT factorization or physical tank
simulation was reached in this failed native run.

The likely source of the spurious near-zero singular values is
SLEPc's **default CROSS solver**, which works with `Jaa.T @ Jaa`
and can lose significant relative accuracy for the smallest
singular values. SLEPc's user manual explicitly discusses this
limitation and the more accurate **CYCLIC** formulation with
`[0 Jaa; Jaa.T 0]`. This is a plausible explanation, **not yet
confirmed by a measured SLEPc spectrum from Docker**.

The smallest-singular-triplet helper now explicitly calls
`svd.setType(SLEPc.SVD.Type.CYCLIC)` before `setFromOptions()`;
the SLEPc options prefixes remain active for research overrides.
The strict rank threshold, 10× ambiguity band, left/right
nullspace certificate, KKT residual gates and original DAE
IFunction checks **are not weakened**. If the certificate still
rejects, the exception prints the actual smallest values and
the norm/cutoff to facilitate a precise follow-up diagnosis.

Two new source-only regressions verify the CYCLIC API selection
and the spectral diagnostics. **10/10 offline tests pass.**
No native rerun has happened for the fix; no qualification claim
may be made until the **single-rank** smoke succeeds. A failure
of CYCLIC must be inspected, **not** bypassed by loosening the
rank threshold.

### Minimal rerun (inside /work Docker)

```bash
python -m py_compile scrimp/utils/rank_reduced_distributed.py \
    tests/test_rank_reduced_distributed.py
python tests/test_rank_reduced_distributed.py

mkdir -p sandbox/outputs/swe_moving_tank/issue43_slepc_native
mpiexec -n 1 python -u tests/test_rank_reduced_distributed.py --native-smoke \
    > sandbox/outputs/swe_moving_tank/issue43_slepc_native/mpi1_cyclic.log 2>&1
rc=$?
echo "MPI 1 CYCLIC exit status: $rc"
tail -n 100 sandbox/outputs/swe_moving_tank/issue43_slepc_native/mpi1_cyclic.log
```

No `set -e`, `exit 1` or `pipefail` is needed for this diagnostic
shell session; do not start MPI 2/4 until MPI 1 passes.

## 9 December 2026 — second native MPI=1 zero-singular-subspace failure; basis reorthogonalization

The user reran the MPI=1 native smoke after explicit CYCLIC selection
(commit `7e412c8`). The earlier `Jaa rank ambiguous near cutoff`
error disappeared, but the first synthetic nullity=2 case then
failed inside `_certify_null_bases`:

```text
UnsupportedDistributedRankReduction: SLEPc null vectors not orthonormal: 0.77744
```

Here `0.77744` is the maximum observed offending absolute
`|v_i.dot(v_j) - delta_ij|`, and the old message does not reveal
whether the failure was a non-unit norm or off-diagonal overlap.
The nullspace operator residual check **preceded** the Gram check
in the original source, so at least that tested kernel direction
had passed the unchanged operator residual threshold. This does
not certify independence of *all* returned kernel vectors.

The correction adds **two-pass modified Gram--Schmidt** to the
separately computed left/right PETSc basis vectors, using only
distributed `Vec.dot`, `Vec.axpy`, `Vec.norm` and `Vec.scale`.
It rejects nonfinite/near-zero input norms and rejects a linearly
dependent or nearly dependent direction rather than silently
reducing the inferred nullity. The original
`||Jaa V||`, `||Jaa^T W||`, orthonormality and reduced/full
KKT/native nonlinear residual checks are still applied **after**
reorthogonalization, without relaxing their tolerance.
The per-direction original norms and independence ratios are
recorded in the native initialization report.

**Local-only tests:** 13/13 pass, including a nonnormal rank-2
matrix whose left/right kernels differ, two independent directions
with raw Gram overlap `0.77744`, a dependent/near-dependent
negative control and a non-kernel direction that must still fail.

**Still pending:** new native MPI=1 smoke. If SLEPc returns two
genuinely dependent vectors for a mathematical nullity of 2,
the stricter independence gate will refuse; do not lower the
threshold or silently accept one vector. MPI 2/4 and the
658-DOF physical solve must not start before MPI 1 native passes.

```bash
cd /work
python tests/test_rank_reduced_distributed.py
LOG=sandbox/outputs/swe_moving_tank/issue43_slepc_native/mpi1_orthonormalized.log
mkdir -p "$(dirname "$LOG")"
mpiexec -n 1 python -u tests/test_rank_reduced_distributed.py --native-smoke \
    > "$LOG" 2>&1
rc=$?
echo "MPI 1 native exit code: $rc"
tail -n 120 "$LOG"
```

## 9 December 2026 — MPI=1 complex PETSc Gram coefficient failure; real-nullspace fix

The native MPI=1 run on `d2c3506` passed the previous spectral
and raw-orthonormality stages, but failed in the **left** kernel's
modified Gram–Schmidt with:

```text
UnsupportedDistributedRankReduction: Non-real or nonfinite left Gram coefficient
```

This error shows only that the code's old `_real_scalar()` test
rejected a PETSc `Vec.dot()` result; the old exception omitted
the actual complex value. The model uses a real mathematical DAE,
but the pinned PETSc installation may use complex scalars, and
SLEPc/CYCLIC can return arbitrary complex phases for zero
singular vectors. This is a plausible cause, **not an observed
numerical imaginary coefficient** from the user's log.

**Mathematical correction.** PETSc `VecDot(x,y)` conjugates the
**second** argument, so the former `previous.dot(current)`
was also the wrong projection orientation for complex data.
For **real** original sparse mass/Jacobian coefficients, use
rank-local `Vec.getArray()` to form real and imaginary parts
of each SLEPc null direction, and construct exactly the
spectrally determined number `k` of independent **real**
basis vectors with two-pass distributed modified Gram–Schmidt.
Reject non-real physical operators, nonfinite coefficients,
incomplete or overcomplete real null bases, and near-dependence.
The original strict operator certificates and full/native
KKT/IFunction acceptance remain unchanged. No matrices or
global FE vectors are gathered to a dense single-rank array.

This also fixes the PETSc inner-product orientation in the
original real-basis Gram–Schmidt helper. Matrix-entry nonfinite
checks are MPI-collective to avoid one-rank-only failure.

**Offline checks:** 16/16 pass (3 additional regressions
cover complex SLEPc phases, incomplete/overcomplete real
subspaces, and PETSc's conjugation convention), source compiles.
**Native MPI=1 not yet run on the new commit.** If the new
rank certificate rejects, inspect its exact diagnostics rather
than adjusting tolerances. The opt-in distributed backend
remains experimental; original serial reference, baseline
solver, and physical pilot source remain untouched.

### First rerun (only MPI=1)

Synchronize `research/sloshing-tank` on the host, then in Docker:

```bash
cd /work
python -m py_compile scrimp/utils/rank_reduced_distributed.py \
    tests/test_rank_reduced_distributed.py
python tests/test_rank_reduced_distributed.py
LOG=sandbox/outputs/swe_moving_tank/issue43_slepc_native/mpi1_real_basis.log
mkdir -p "$(dirname "$LOG")"
mpiexec -n 1 python -u tests/test_rank_reduced_distributed.py --native-smoke \
    > "$LOG" 2>&1
rc=$?
echo "MPI 1 native exit code: $rc"
tail -n 120 "$LOG"
```

Do not start MPI 2/4 or the 658-DOF tank until MPI 1 native
nullity 0/1/2 tests all PASS.

## 9 December 2026 — MPI=1 native Gram reveals CYCLIC zero-mode overcount

**Actual MPI=1 inspection from user** on `1ceb1cb`: PETSc is built
with `numpy.complex128` scalars. PETSc and NumPy computed **identical**
vector norms and Gram coefficients, so this is not a PETSc array-reading
error. The spectral CYCLIC path delivered **three** candidate zero
directions in both left/right subspaces, but the toy operator's
mathematical `Jaa` has rank 2 and nullity **2**.

Numerically, the 3×3 candidate Gram eigenvalues are

- LEFT: approximately `[0, 1, 1.09573668]`
- RIGHT: approximately `[0, 1, 1.28965843]`.

The first vector norm was only `0.3094134` (left) or `0.5381992`
(right), while the last two had unit norms and were orthogonal.
The complete set is **linearly dependent** (Gram rank 2).
There is no possible orthonormal three-vector basis for this
two-dimensional kernel.

**Mathematical origin:** CYCLIC SVD uses `H(A)=[0 A; A* 0]`, whose
zero eigenvalue multiplicity equals **twice** the nullity of a square
rank-deficient `A`. Near-zero cyclic eigenmodes can therefore
overcount independent real left/right null directions if naïvely
treated as distinct singular triplets. Merely repeating
Gram–Schmidt cannot fix this.

**Experimental revision:** `_realify_null_basis()` now forms
the bounded, replicated small Gram matrix of **distributed PETSc**
real/imag SLEPc kernel candidate vectors and determines its
numerical rank by a gap-checked eigendecomposition. It constructs
orthonormal real PETSc linear combinations for this actual
subspace, not one per cyclic near-zero triplet. All FE matrices
and vectors remain distributed; only a tiny (up to 2*(cap+1))
Gram matrix is replicated. The returned report contains the
raw near-zero triplet count, observed real nullity, Gram
eigenvalues, rank cutoff, and mode overcount. Independently
check left/right extracted dimensions agree, and preserve the
existing original `||Jaa V||`, `||Jaa^T W||`, basis orthogonality,
full original KKT, original nonlinear IFunction and rollback
gates.

**Scope and limitation:** Gram rank certifies the dimension of
the **extracted candidate subspace**, not by itself the absence
of every possible *unfound* kernel vector. This is a conservative
experimental initial candidate requiring native full-KKT and
physical residual acceptance. A separate comprehensive
distributed rank-completeness certification remains essential
before declaring #43 fully qualified or changing defaults.

**Offline checks:** 17/17 PASS. The extra regression is based
directly on the MPI=1 vector coefficients provided by the user
and reproduces Gram rank 2 from 3 cyclic modes (both left and
right), without loosening the original FE/SVD thresholds.

**New native MPI=1 gate (pending)**:

```bash
cd /work
python tests/test_rank_reduced_distributed.py
LOG=sandbox/outputs/swe_moving_tank/issue43_slepc_native/mpi1_gram_rank.log
mkdir -p "$(dirname "$LOG")"
mpiexec -n 1 python -u tests/test_rank_reduced_distributed.py --native-smoke \
    > "$LOG" 2>&1
rc=$?
echo "MPI 1 native exit code: $rc"
tail -n 120 "$LOG"
```

No MPI 2/4 or real tank test until MPI=1 passes.
No `master` merge, no Actions, no physical solver changes.

## 9 December 2026 — native synthetic MPI 1/2/4 qualified

Following the complex-PETSc CYCLIC zero-mode and Gram-rank diagnostics,
the right/left **raw** zero-triplet counts were found to vary across MPI
partitions (including right=3, left=2 on MPI=4 for a true nullity-2 toy
operator). The first raw-count comparison incorrectly rejected before
independent real-basis construction. The correct gate now compares the
dimensions of real independent left/right kernels, then checks the
original PETSc nullspace operators, orthogonality and KKT residuals.

Final local regression (on the research branch):
- 18/18 source-only tests PASS, including asymmetric raw CYCLIC counts;
- MPI=1 native nullities 2/0/1 PASS, original KKT residuals
  2.458594029e-15 / 3.775166432e-16 / 3.764949454e-16;
- MPI=2 PASS, respective residuals
  7.545753286e-16 / 3.775166432e-16 / 2.355138688e-16;
- MPI=4 PASS, respective residuals
  1.744840279e-15 / 3.775166432e-16 / 2.603703786e-16.

**Next, first real-physics gate only**: run the existing 658-DOF
inviscid four-step BDF command shown in this document with
`SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED=1` under MPI=1, saving its complete
report and stdout. Check `rank_reduced_distributed` is actually selected,
Jaa real nullity=2, reduced KKT size=328, original nonlinear IFunction and
differentiated constraints, exact prescribed differential initialization,
and four accepted states transitions without nonlinear/linear failures.
Compare to the separately qualified serial reference. Do not start
MPI=2/4 physical experiments if this first gate fails. Do not interpret
the synthetic qualification as general nullspace completeness or full #43
acceptance. Keep the experimental backend off by default; no master merge,
release or automatic GitHub CI.

## 9 December 2026 — first physical 658-DOF MPI=1 SVD failure

The native inviscid tank BDF run with
`SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED=1`, mesh size 0.025,
Q9, dt=0.0005, final time 0.002, MPI=1 **failed before the reduced
KKT could be assembled**. Its report records:

```text
UnsupportedDistributedRankReduction:
SLEPc scrimp_dae_rank_right_: only 14 of 9 smallest triplets converged
```

This error text was misleading: `getConverged()` returned **14**
(`nsv=9`), so the refusal was caused by the separate
`getConvergedReason() <= 0` gate (unless the SLEPc API returns an
unexpected status); the original error did not expose the actual
reason code, iterations, or singular spectrum. Synthetic MPI 1/2/4
qualification does not settle this larger physical SVD convergence.

A fail-closed diagnostic revision reports `reason`, `iterations`,
`converged`, `requested`, and the first `min(nconv,2*nsv)` **actual
computed singular values**. It does **not** accept nonpositive
SLEPc reasons, relax nullity/rank cutoffs, or change the full physical
residual acceptance. A source-only regression reproduces the anomalous
`nconv=14, nsv=9, reason=-1` situation, including a positive
candidate at the last available position.

**Next gate:** synchronize `research/sloshing-tank`, run the
offline test suite, then rerun the identical physical MPI=1
configuration in a **fresh output directory** with complete stdout.
Stop at first native failure. Do not start physical MPI=2/4 or alter
SLEPc iteration limits, target shifts or eigenvalue filters before
inspecting the actual convergence reason and spectrum. The larger
problem may require a qualified spectral strategy for interior
singular values rather than simply a larger `max_it`.

## 9 December 2026 — CYCLIC EPS setup override confirmed; user-EPS probe staged

The user's native 4x4 PETSc/SLEPc inspection after `setFromOptions()`
confirmed that CYCLIC honors the intended options **before** setup
(`EPS.which=7`, target `1e-4`, `ST=sinvert`, shift `1e-4`,
explicit matrix). After `SVD.setUp()`, `EPS.which=11`
(user-defined comparison) and target `0`; `ST=sinvert` and shift
`1e-4` remain unchanged.

This is the documented SLEPc 3.26.1 default CYCLIC behavior:
`SVDSetUp_Cyclic()` installs `SlepcCompareSmallestPosReal` and resets
the internal EPS target to zero when its EPS was created internally.
The C implementation supports `SVDCyclicSetEPS()`; a user-supplied
EPS disables those automatic selection/target assignments. This
**does not prove** that the user's previous spectral run used the
unshifted algorithm: the ST shift remained correctly configured.

A **source-only** diagnostic script now exists at
`sandbox/probe_issue43_user_eps.py` (research branch only).
It builds a singular 4x4 PETSc matrix, attaches an explicitly
configured `SLEPc.EPS` with `TARGET_MAGNITUDE`, nonzero shift,
explicit CYCLIC matrix, PETSc/MUMPS and the original `1e-12`
spectral tolerance. It checks post-setup state and reports the
resulting singular values. It **does not modify** the SCRIMP
initializer and is not qualified until executed in the user's Docker.

Run initially on MPI=1:

```bash
cd /work
python -m py_compile sandbox/probe_issue43_user_eps.py
timeout --signal=TERM --kill-after=5s 90s \
  mpiexec -n 1 python -u sandbox/probe_issue43_user_eps.py
```

Only after native proof of the user-EPS path should a separate
opt-in generic backend be considered. Do not select a fixed
shift for all FE problems or infer a certified nullity merely
from an EPS target. No Actions, release or master change.

## 9 December 2026 — user-EPS setup qualified, SVD triplets NOT recovered

The user's native 4x4 singular-matrix probe succeeded in configuring
CYCLIC with an externally supplied EPS:

```text
explicit=True, EPS.which=TARGET_MAGNITUDE=7,
EPS.target=0.1, ST=sinvert, ST.shift=0.1,
EPS requested=6
PASS_ISSUE43_USER_EPS_SETUP
SVD reason=1 iterations=1 converged=0 requested=3
FAIL_ISSUE43_USER_EPS_SOLVE
```

The previous probe printed `FAIL` but exited **0**; this was a probe
status bug, now corrected. SVD `reason=1` is *not* enough:
`SVD.getConverged()==0` means **no usable SVD triplets**.

SLEPc 3.26.1 `SVDSolve_Cyclic()` calls the EPS eigensolver, obtains
its eigenvalues, then retains only values with real part **strictly
positive**. In particular, exact zero eigenvalues of the Hermitian
cyclic block `H(A)=[0 A; A* 0]` do not become SVD triplets through
that filter. Consequently the user-supplied EPS setup success is not
a qualified fix for recovering rank-deficient `Jaa` nullspaces.

Research-only probe change `ec28be9e` reports the **raw EPS reason,
converged count and all returned eigenvalues**, alongside SVD's
filtered triplets, to distinguish a converged zero eigenspace from an
EPS failure. It returns nonzero if the triplets remain unresolved.
No change to the generic SCRIMP solver or acceptance policy.

**Next small native gate**:

```bash
cd /work
python -m py_compile sandbox/probe_issue43_user_eps.py
timeout --signal=TERM --kill-after=5s 90s \
  mpiexec -n 1 python -u sandbox/probe_issue43_user_eps.py
rc=$?
echo "Probe exit status: $rc"
```

If EPS converges on zero modes yet CYCLIC drops them, the principled
next candidate is a generic **direct Hermitian EPS nullspace**
extractor on the distributed cyclic matrix, retaining the zero
eigenvectors and separating their algebraic left/right components
with independent distributed Gram/operator certificates. A bounded
resolved spectral gap and completeness checks would still be needed;
no fixed physical nullity or blind use of SVD reason. Keep #43 open
until native physical and MPI validation.

## 9 December 2026 — root cause of missing SVD triplets; direct EPS prototype

The user reran the small singular 4x4 synthetic test after the EPS
diagnostic revision. Native result:

```text
EPS reason=1 iterations=1 converged=8 requested=6
EPS eigenvalues: 0, -1.3878e-17 (three times), +2, -2, +3, -3
SVD reason=1 iterations=1 converged=0 requested=3
```

This precisely identifies a limitation of `SVD.CYCLIC` for recovering
nullspaces, rather than a failure of the underlying Hermitian EPS
eigensolver. SLEPc 3.26.1 `SVDSetUp_Cyclic()` limits its available SVD
subspace to `min(eps.ncv, min(M,N))`; `SVDSolve_Cyclic()` examines
only the *first* `min(eps.nconv,svd.ncv)` EPS eigenvalues and retains
only those with strictly positive real part. On this 4x4 singular
operator the first four values are the four zeros, so **no triplets**
survive, even though EPS converged to `+2` and `+3` as later
eigenpairs. Source: SLEPc `src/svd/impls/cyclic/cyclic.c`,
`SVDSetUp_Cyclic` and `SVDSolve_Cyclic`.

A separate **research-only, MPI=1, tiny synthetic** script
`sandbox/probe_issue43_direct_eps_kernel.py` now probes EPS directly,
without `SVD.CYCLIC`. It constructs sparse
`H(A)=[0 A; A^T 0]` from PETSc `MatNest` converted to AIJ, uses
Krylov-Schur with `TARGET_MAGNITUDE`, shift-invert/LU/MUMPS and
`1e-12` EPS tolerance, then checks the raw zero eigenpair residuals,
the separation from nonzero eigenvalues, and the independent *real*
ranks of the left/right zero-eigenspace projections against the known
rank-two example. Inspecting all eight coefficients is permissible
only for this tiny MPI=1 probe; the eventual generic implementation
must use distributed PETSc vectors, bounded Gram matrices, operator
certificates and a reliable rank-completeness criterion.

**The new probe is NOT yet natively qualified** and does not change
SCRIMP's distributed initializer or defaults. Execute after pulling
the research branch on the host:

```bash
cd /work
python -m py_compile sandbox/probe_issue43_direct_eps_kernel.py
timeout --signal=TERM --kill-after=5s 90s \
  mpiexec -n 1 python -u sandbox/probe_issue43_direct_eps_kernel.py
rc=$?
echo "Direct EPS probe exit: $rc"
```

Only if this native gate passes should a model-independent, MPI
distributed EPS extractor be developed and compared with the
already-qualified serial physical oracle. No physical 658-DOF rerun
or MPI2/4 qualification yet; issue #43 remains open.

## 9 December 2026 — direct EPS MPI 1/2/4 probe staged

The user's native serial `sandbox/probe_issue43_direct_eps_kernel.py`
run **passed** with `H(A)` as PETSc `seqaij` (8x8). EPS Krylov-Schur
returned reason=1, eight eigenpairs in one iteration:
`0, ~0, ~0, ~0, +2, -2, +3, -3`.
Every eigenpair residual was below 9e-15, and the real left/right
nullspaces each had dimension 2. Both
`PASS_ISSUE43_DIRECT_EPS_ZERO_EIGENSPACE` and
`PASS_ISSUE43_DIRECT_EPS_LEFT_RIGHT_KERNELS` were observed;
the process exited 0. **This is only a synthetic MPI=1 result.**

The next separate research-only probe,
`sandbox/probe_issue43_direct_eps_mpi.py`, targets MPI 1/2/4 without
gathering FE matrices or PETSc eigenvectors. It builds an explicit
distributed Hermitian `MatNest` converted to AIJ, computes its interior
zero eigenpairs with native EPS and MUMPS, then distributes their
left/right halves with `PETSc.Scatter` into the native `Jaa` layouts.
It reuses the SCRIMP real Gram-rank and original `Jaa`/`Jaa.T` kernel
certificate helpers rather than implementing a separate reduced KKT.
Two small synthetic matrices are tested: diagonal rank-2 and genuinely
nonnormal rank-2 (different left/right kernels). A fixed shift of 0.1
and expected nullity 2 are **synthetic test data only**, never proposed
as generic production defaults. All eigenpair/operator checks fail
closed, and no physical FE arrays are gathered.

**Native distributed execution still pending.** After pulling the
research branch on the host, from `/work` in Docker:

```bash
cd /work
python -m py_compile sandbox/probe_issue43_direct_eps_mpi.py
for N in 1 2 4; do
    echo "=== MPI=$N ==="
    timeout --signal=TERM --kill-after=5s 90s \
      mpiexec -n "$N" python -u sandbox/probe_issue43_direct_eps_mpi.py \
      > "sandbox/outputs/swe_moving_tank/issue43_direct_eps_mpi${N}.log" 2>&1
    RC=$?
    echo "Exit: $RC"
    tail -n 50 "sandbox/outputs/swe_moving_tank/issue43_direct_eps_mpi${N}.log"
    if [ "$RC" -ne 0 ]; then break; fi
done
```

If all MPI ranks pass, *then* consider a generic experimental direct
EPS kernel module and opt-in physical integration. This smoke does not
prove completeness of arbitrary interior FE eigenspaces; a bound on
the unresolved nullspace and a resolved first nonzero pair are still
necessary. Keep the existing SVD backend and serial reference intact.
Do not start the physical 658-DOF case or merge into master until
distributed synthetic certification succeeds.

## 9 December 2026 — direct EPS MPI=2 zero-half diagnosis

Native `sandbox/probe_issue43_direct_eps_mpi.py` results:

- **MPI=1**: diagonal and nonnormal small matrices PASS. Real left/right
  nullities both 2; original operator null residuals respectively
  `7.174e-16` and `3.036e-14`.
- **MPI=2**: the diagonal Hermitian EPS problem **converged** in one
  iteration, eight eigenpairs; the next step raised
  `left SLEPc direction 0 invalid norm 1.80702825e-16`
  inside `_realify_null_basis`. MPI=4 was not run.

This is compatible with legitimate `H(A)` zero eigenvectors lying
entirely in one half: `(w,0)` with `A.T w=0`, or `(0,v)`
with `A v=0`. Unlike SVD singular vectors, an EPS zero-eigenvector
does **not** necessarily supply a nonzero candidate to **both**
left and right kernels. The original source probe erroneously
passed near-zero half-vectors to the generic realification routine,
which correctly rejects near-zero input.

Research-only probe change `9ca1ad2` selects each projected half
independently **before normalization** using globally collective PETSc
Vec norms, relative full-vector norm and the already-verified EPS
eigenpair defect. It verifies
`||x||^2 = ||x_left||^2 + ||x_right||^2` after distributed
`PETSc.Scatter`; genuine left/right directions still undergo the
same real Gram-rank and original `A/A.T` null residual certificates.
The zero-half selection is **not** a relaxation of the physical
nullspace or full-KKT acceptance criteria. The smoke logs projected
norms and skipped halves so rank-dependent behavior is visible.

Companion source-only `tests/test_issue43_direct_eps_half_projection.py`
(`64c3987`) tests pure left, pure right, mixed projections,
residual-scale rejection, nonconservative scatter and nonfinite/invalid
norms. Neither the SCRIMP backend nor the physical tank model is
modified.

**Native gate pending**, after pulling the research branch on Ubuntu:

```bash
cd /work
python tests/test_issue43_direct_eps_half_projection.py
python -m py_compile sandbox/probe_issue43_direct_eps_mpi.py
for N in 1 2 4; do
    LOG="sandbox/outputs/swe_moving_tank/issue43_direct_eps_mpi${N}_zero_halves.log"
    timeout --signal=TERM --kill-after=5s 90s \
      mpiexec -n "$N" python -u sandbox/probe_issue43_direct_eps_mpi.py \
      > "$LOG" 2>&1
    RC=$?
    echo "MPI=$N exit=$RC"
    tail -n 60 "$LOG"
    if [ "$RC" -ne 0 ]; then break; fi
done
```

This still only qualifies bounded **synthetic** MPI operator/kernels,
not arbitrary numerical-rank completeness or the physical 658-DOF
DAE. Keep #43 open; no Actions, release or master changes.

## 9 December 2026 — MatNest MPI global block index mapping

Native `MPI=1` direct EPS probe again passed both rank-two
synthetic cases, with real left/right nullities 2 and strict original
operator residuals. The source-only six pure/mixed projected half
tests also passed.

The subsequent `MPI=2` direct EPS test converged all eight
eigenpairs of the diagonal synthetic 8x8 Hermitian operator, but
all four zero eigenvectors appeared to be *purely right-sided* with
`left_norm=1e-17..2e-16` and `right_norm=1`. The updated probe
correctly refused the missing left nullspace.

**Root-cause hypothesis (strong, not yet native-verified):**
The probe incorrectly scattered the split `H(A)` eigenvectors by
assuming global indices `[0,n)` and `[n,2n)`. PETSc MatNest
global ordering is MPI rank-local/interleaved by default; the actual
global DOF positions of the two nested blocks must be obtained
from the MatNest's `getNestISs()`. Splitting at a fixed `n` may
represent MPI ownership regions rather than the left/right fields,
explaining the otherwise impossible result of four independent zero
eigenvectors in a two-dimensional right nullspace. The
`MPI=1` ordering masks this error.

The **probe-only** correction `1d7e2bf` retrieves
`_, nest_column_iss = nest.getNestISs()` before converting the
distributed MatNest to AIJ; the two PETSc VecScatter operations now
use the *actual global block column IS indices* while preserving
`A`'s native left/right Vec layouts. The code checks local index
count/range, conserves global eigenvector norm across both halves,
and rejects mutually nonorthogonal zero EPS eigenvectors before
real Gram and native original-operator certificates.
Static source regression `ed3c3f5` guards against reintroducing
global fixed offsets. The SCRIMP backend and physical model are
unchanged. Neither MPI2 nor MPI4 are natively qualified yet.

**Native gate:** after updating the host research branch,
`python tests/test_issue43_direct_eps_half_projection.py` and
`mpiexec -n 1/2/4 python -u sandbox/probe_issue43_direct_eps_mpi.py`,
stopping on first error and recording diagnostic logs. The full
physical 658-DOF case, arbitrary numerical nullity/completeness,
MPI scaling and KKT/IFunction residual gates remain pending.

## 9 December 2026 — experimental direct-EPS backend integrated as strict opt-in

The user's native `sandbox/probe_issue43_direct_eps_mpi.py` qualification
now **passes MPI 1, 2, and 4** for both the rank-2 diagonal and the
nonnormal matrices, with a retained global nullity of 2 on both
sides. Six native cases passed with maximum original `A/A.T` kernel
defects ranging from `1.413e-16` to `4.564e-14`.
All seven source-only half-projection tests also passed.

The experimental direct Hermitian EPS spectral extractor is now in
`scrimp/utils/rank_reduced_hermitian_eps.py` and is reachable through
the **existing** sparse-index DAE/KKT solver only when:

```bash
SCRIMP_DAE_ALGEBRAIC_BACKEND=sparse
SCRIMP_DAE_RANK_REDUCED_REFERENCE=0
SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED=1
SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps
SCRIMP_DAE_RANK_EPS_SHIFT=<positive value chosen for this experiment>
```

The previous `SVD.CYCLIC` engine remains the **default** (`svd`);
nothing is enabled automatically in SCRIMP or in the physical model.
The numerical shift is **mandatory** for this experimental pathway:
there is no arbitrary default and no assumption of a particular
physical nullity. The shift must be outside the numerical null band,
and a resolved nonzero spectral gap must subsequently show that the
shift lies closer to zero than to the nearest positive singular
value. If not, the method **rejects** the attempted initialization.

The new engine constructs the distributed sparse Hermitian block
matrix with `MatNest` and its actual global column index sets,
uses a bounded EPS Krylov-Schur target/shift-invert LU/MUMPS search,
checks individual original Hermitian Ritz-vector residuals and
orthogonality, rejects values near the original relative-rank
threshold, reconstructs independent real left/right bases with
distributed PETSc/Gram operations, verifies a balanced `2*k`
Hermitian zero multiplicity, and runs unchanged original
`Jaa*v`/`Jaa.T*w` certificates. Only then does the existing
rank-reduced KKT/MUMPS/reaction reconstruction path execute;
the caller's full original KKT and nonlinear IFunction checks remain
mandatory.

Bounded EPS requests start at up to six eigenpairs and expand only
if no admissible first nonzero pair bounds the nullspace. A positive
EPS convergence reason alone does **not** establish completeness.
Even the bounded gap and returned Ritz residuals establish only a
numerical, experimentally qualified rank under the SLEPc small-
eigenpair ordering; a mathematical guarantee of all missed interior
modes requires stronger spectral enclosure methods.

**Native validation of the new integrated engine remains PENDING.**
The following steps should be run on the user’s Docker, after
fast-forwarding `research/sloshing-tank` on the Ubuntu host:

```bash
cd /work
python -m py_compile \
  scrimp/utils/rank_reduced_hermitian_eps.py \
  scrimp/utils/rank_reduced_distributed.py \
  scrimp/utils/sparse_index_reduced_dae.py \
  tests/test_issue43_hermitian_eps_engine.py
python tests/test_issue43_hermitian_eps_engine.py
python tests/test_rank_reduced_distributed.py
SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps \
SCRIMP_DAE_RANK_EPS_SHIFT=0.1 \
timeout --signal=TERM --kill-after=5s 90s \
  mpiexec -n 1 python -u \
  tests/test_rank_reduced_distributed.py --native-smoke
```

If MPI=1 native integrated synthetic KKT passes, repeat MPI=2
and MPI=4 (distinct logs, stop at first failure), verifying original
KKT residuals and all nullities 2, 0, 1. Only *after* these gates
does the physical 658-DOF MPI=1 experiment with its previously
observed gap (~0.00268) and an explicitly chosen shift (e.g.
`SCRIMP_DAE_RANK_EPS_SHIFT=1e-4`) become meaningful.

No GitHub Actions, no master/release changes, no physical result
claimed. #43 remains open.

## 9 December 2026 — integrated direct EPS nine synthetic native KKT cases PASS

The user ran **the integrated**, opt-in direct Hermitian EPS
`SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps` with
`SCRIMP_DAE_RANK_EPS_SHIFT=0.1` on all three original differentiated
KKT scenarios under MPI=1/2/4. Both source-only suites also passed:
four new EPS engine tests and nineteen existing rank-reduction tests.

All nine integrated synthetic KKT cases **passed**, including an
invertible algebraic Jacobian (nullity zero) and two singular cases
(nullity one and two). The reported `original_KKT_residual` values
were:

| Case | MPI=1 | MPI=2 | MPI=4 |
|---|---:|---:|---:|
| nullity 2 | 4.436705381e-16 | 7.516079375e-16 | 3.653648254e-16 |
| regular/nullity 0 | 3.775166432e-16 | 3.775166432e-16 | 3.775166432e-16 |
| nullity 1 | 4.215742109e-14 | 5.790271248e-13 | 1.243623248e-14 |

All are comfortably below the original `1e-9` test threshold.
The old test's printed label `PASS_ISSUE43_DISTRIBUTED_SLEPC`
was misleading when EPS was selected; research-only commit
`4b5b849` now labels passes by `ans.report['spectral_engine']`.
This output-label fix does not affect the solver or numerical checks.

### Mathematical policy

For a square `Jaa` of rank `m-k`, reduction is based on the
*zero* singular subspace, which is exactly the zero eigenspace
of `H(Jaa)`. The direct EPS approach therefore targets the relevant
mathematical subspace. **The SVD method is mathematically valid as
well**; the observed loss of null modes is specific to the employed
SLEPc `SVD.CYCLIC` conversion and convergence behavior, not to the
SVD itself. For regular `Jaa`, `k=0` must also be accepted.

Keeping `svd` as the experimental distributed default is
**temporary during qualification**, not a permanent design choice.
After full physical MPI=1 and subsequent MPI qualification (including
native KKT, original nonlinear IFunction and negative cases), choose
one generic EPS-based kernel method and remove redundant experimental
SVD routing where it is genuinely obsolete. A manually selected
spectral shift is a research probe requirement, not an acceptable
permanent generic API; selection/conditioning must eventually be
resolved without hardcoding the moving-tank `Jaa` nullity or
its observed gap.

### Next native physical gate: MPI=1 only

Repeat the already-qualified serial reference's physical
658-DOF inviscid moving-tank parameters using the experimental
distributed EPS backend and a *temporary explicit diagnostic shift*
`1e-4`, which lies below the previously observed first positive
singular value `~2.68e-3`. Preserve the original
`SCRIMP_DAE_RANK_RELATIVE_CUTOFF`, KKT/IFunction and BDF
acceptance requirements. Save in a **fresh output directory**;
after the run, use
`python sandbox/swe_moving_tank_tests.py --check-output <OUT>`
and inspect `report.json`, including
`rank_reduced_distributed.hermitian_eps_attempts`,
`hermitian_eps_eigenvalues`, `nullity_jaa`, reduced size,
original KKT and nonlinear IFunction residuals. The physical run
has **not yet been executed with EPS**; do not claim qualification
until then. No master/release changes or GitHub Actions.

## 9 December 2026 — physical EPS MPI=1 algebraic LSQR failure and bordered reconstruction

The first physical opt-in direct-EPS run was performed at
`h=0.025`, `CG2/CG2`, `Q9`, `nu=0`, `BDF`, `dt=0.0005`,
`T=0.002`, 658 total DOFs, MPI=1, with the **experimental**
`SCRIMP_DAE_RANK_EPS_SHIFT=1e-4`. Its status is **FAILED**:

```text
UnsupportedDistributedRankReduction:
 Original Jaa algebraic rate reconstruction failed: 2.70209e-07
```

This failure happened in `_distributed_rates()` **after** the
direct EPS spectral extraction, real nullspace and reduced KKT
assembly/solution, at the final `KSP.LSQR` solve of
`Jaa * adot = b_alg - Jad * xdot`. It occurred before the
original full KKT and nonlinear IFunction checks or any accepted BDF
states. The saved `report.json` contains only the failure and
traceback, **not** the spectral/KKT diagnostics; the physical
rank/gap is therefore not independently evidenced in that report.
No numerical tolerance change is justified.

The serial reference reconstructs algebraic rates via the truncated
SVD/pseudoinverse, but the distributed native implementation uses
plain LSQR on the singular potentially ill-conditioned Jaa. A
positive LSQR KSP convergence reason does not imply the original
linear system residual meets SCRIMP's independently enforced
`1e-10*max(1,||rhs||)` bound.

A new **experimental, sparse, native distributed bordered MUMPS**
algebraic reconstruction is implemented in
`scrimp/utils/rank_reduced_algebraic_bordered.py`:

```text
[ Jaa   W ] [ adot ] = [ rhs ]
[ V.T   0 ] [ mu   ]   [   0 ]
```

Here `W` and `V` are already-certified real orthonormal left/right
kernels. For compatible RHS, the multipliers `mu` should vanish;
`V.T * adot = 0` chooses the same nullspace-orthogonal gauge.
The solver never forms normal equations, a global dense
pseudoinverse, or a full FE gather. It uses distributed original
`Jaa` CSR data and PETSc/MUMPS and checks the **original**
`Jaa*adot=rhs` defect, the bordered residual and gauge, using the
same strict numerical acceptance threshold as before.

Research-only integration `180eb7a` makes `bordered_mumps`
the **default for the opt-in EPS spectral engine**. The historical
SVD experimental path still uses `lsqr` by default for a
controlled comparison, and
`SCRIMP_DAE_RANK_ALGEBRAIC_RATE_SOLVER=lsqr|bordered_mumps`
allows an explicit negative/positive control during research.
This is **temporary qualification scaffolding**, not a permanent
two-engine architecture. Diagnostics identify the reconstruction
method. The original full-KKT and IFunction gates are unchanged.

New native regression `tests/test_issue43_algebraic_bordered.py`
(`2d1365e`) exercises a diagonal nullity-two operator, a genuinely
nonnormal rank-two operator with different left/right kernels, a
regular matrix, and an incompatible RHS that **must fail**
against the original unbordered equation. All MPI 1,2,4 are intended
to be checked.

**None of these new bordered reconstructions has been run natively
yet.** Run the small bordered test and then the original integrated
EPS KKT suite under MPI=1,2,4, stopping on first failure, before
any new 658-DOF physical attempt. The physical case remains
`INCOMPLETE_OR_FAILED`, issue #43 remains open, no Actions,
master or release changes.

## 9 December 2026 — bordered-rate native MPI 1/2/4 and integrated physical follow-up

Native user Docker qualification of research commits through
`7b7b2ba` succeeded. The new `tests/test_issue43_algebraic_bordered.py`
suite passed four cases on **each** of MPI=1, MPI=2, MPI=4:
diagonal rank-deficient `Jaa`, nonnormal with distinct left/right
kernels, regular `Jaa`, and an **incompatible algebraic RHS negative
control** (rejected). Compatible bordered solves had zero or
`4.965e-16` original algebraic residuals; reported gauge error was zero.

The *integrated* `SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps` + default
`bordered_mumps` native original-KKT synthetic tests also
**passed 9/9** under MPI=1/2/4:

| Jaa nullity | MPI=1 | MPI=2 | MPI=4 |
|---|---:|---:|---:|
| 2 | 4.436705381e-16 | 7.516079375e-16 | 3.653648254e-16 |
| 0 | 8.441528768e-17 | 8.441528768e-17 | 8.441528768e-17 |
| 1 | 4.215742109e-14 | 5.790271248e-13 | 1.243623248e-14 |

Each is an **original**, unreduced augmented KKT residual.
No original tolerance was changed. The 4/4 source-only Hermitian
EPS engine tests also passed. Native output prints
`ISSUE43_EPS_SPECTRAL` and `ISSUE43_EPS_REDUCED_KKT` before
algebraic reconstruction.

### Physical viscosity semantics for the next comparisons

`sandbox/swe_moving_tank_scrimp.py` has two alternative **weak
representations** of **one** viscous dissipative mechanism within the
same mixed port-Hamiltonian PFEM method. The `direct` brick inserts
`-4*rho*nu*alpha_h*Grad(e_u)*Grad(Test_alpha_u)` directly.
The explicit `resistive_port` representation (historical input
alias `pfem`) instead introduces algebraic
`f_r=Grad(e_u)`, `e_r=4*rho*nu*alpha_h*f_r` on a DG space
and the resistive power `-int e_r*f_r`. The **resistive-port
representation** replaces the direct viscous brick rather than
augmenting it. There is no independent normal
wall-stress boundary brick or a certified complete shell load.

For the first physical EPS attempt and its exact-repeat control,
`--nu 0 --viscosity-form direct` gives the **inviscid** equations,
so viscosity cannot explain the earlier `2.70209e-07`
`Jaa*adot-r` LSQR residual. With `--nu 0 --viscosity-form pfem`,
viscous stress/power also vanish, **but the PFEM resistive port
unknowns/constraints remain in the native algebraic DAE**, with a
different matrix size and potentially different conditioning. Thus
native direct and PFEM must be qualified separately after the new
rank-reduced initializer passes the direct physical case; adding
nonzero physical viscosity merely to regularize the initializer
would change the model and is not acceptable.

**Next native physical experiment NOT YET RUN:** repeat the original
inviscid 658-DOF MPI=1 `direct` case in a fresh output directory,
using the direct EPS spectral engine, experimental shift `1e-4`,
and default bordered-MUMPS algebraic rate reconstruction. Record
both pre-reconstruction diagnostic log lines and all original
KKT/IFunction and BDF physical gates. If it fails, do not claim a
qualified physical run; inspect the precise failing certificate.
Only after that, perform MPI2/4 and a distinct viscous/PFEM
comparison. No master, release or Actions changes.

## 9 December 2026 — physical direct EPS bordered MPI=1 native BDF PASS

**FIRST SUCCESSFUL PHYSICAL RUN** of the experimental distributed
Hermitian-EPS left/right kernels + rank-reduced KKT + bordered
PETSc/MUMPS algebraic-rate reconstruction, using the *unchanged*
physical 1-D translating/rotating shallow-water model.

The user's native Docker command ran the original
`sandbox/swe_moving_tank_scrimp.py` with MPI=1, inviscid
`--viscosity-form direct --nu 0`, `h=0.025`, `CG2/CG2`,
`Q9`, `BDF dt=0.0005 T=0.002`, and the research-only explicit
EPS spectral shift `SCRIMP_DAE_RANK_EPS_SHIFT=1e-4`. No physical,
FE, DAE or KKT tolerances were changed.

Native evidence:

```text
ISSUE43_EPS_SPECTRAL nullity=2 Jaa_size=332 gap=0.00268288564
  shift=0.0001 null_max_defect=4.36701806e-14
  attempts=[{'requested': 6, 'converged': 7, 'reason': 1, 'iterations': 5}]
ISSUE43_EPS_REDUCED_KKT size=328 residual=1.93154507e-14
  mumps_reason=4
SPARSE DAE augmented KKT residual refinement=0:
  8.015453486236e-13, KSP reason=4, iterations=1
UNIFIED STATUS: PASS_NATIVE_SOLVE_WITH_DIAGNOSTICS
PASS_SAVED_NATIVE_SOLUTIONS ... cases=1
```

The previous direct-EPS + rank-deficient LSQR reconstruction was
correctly rejected at `2.70209e-07` in the original Jaa-rate
residual. **Bordered MUMPS now passes the full native initializer's
original DAE/KKT acceptance gates**, and the subsequent BDF solve,
physical diagnostics, and independent saved-state verification pass.

Recorded physical diagnostics: final H `22396.5216 J`, external
work `0 J`, viscous loss `0 J`, final accepted-state trapezoidal
energy-ledger defect `-6.43998e-05 J` (maximum relative
`2.875e-09`), maximum relative wall speed
`3.427e-17 m/s`, maximum momentum reconstruction defects
`|P-Pcheck|=4.213e-16`,
`|Ptheta-Ptheta_check|=1.421e-13`.
The original driver explicitly warns: no certified complete
wetted-wall load or exact PETSc TS internal-stage Hamiltonian
identity. This success is **physical MPI=1 only**;
reference-series numerical parity, MPI physical ranks 2/4,
nonzero viscosity and explicit PFEM viscous port remain separate
qualification gates. `SCRIMP_DAE_RANK_EPS_SHIFT=1e-4` is *not*
a generic automatically selected algorithm parameter.

### MPI physical execution caution and next smoke

The full reporting driver currently performs
`run_native_case(): folder.mkdir(..., exist_ok=False)` on all
processes, then writes common CSV/JSON/NPZ in `run_unified()`
without rank-0 serialization. It is **not safe** to simply change
the previous full-driver command to `mpiexec -n 2` or `-n 4`:
concurrent output creation/writes may fail or corrupt evidence.

Research-only `sandbox/probe_issue43_physical_mpi.py`
(commit `9b9de1f`) reuses the *exact existing* model-creation
function, direct inviscid physics, GetFEM FE, BDF and EPS+bordered
backend. It allocates a unique per-rank output directory,
so the shared reporting functions are **never invoked**.
It checks each rank's native initializer PASS, unchanged
differential initial states, two hidden constraints, 328 reduced
KKT size, original initial residual/tangency, positive PETSc TS
convergence reason, agreed accepted BDF time grids and exact
final time. It does *not* claim or write MPI wall/energy parity
or certify the full rank-0 saved-field reporting workflow.

**Native status of this new physical MPI probe: NOT RUN**.

Use after fast-forwarding `research/sloshing-tank` on host;
MPI=1 first, then MPI=2, MPI=4, fresh output per attempt:

```bash
cd /work
python -m py_compile sandbox/probe_issue43_physical_mpi.py
for N in 1 2 4; do
  ROOT="sandbox/outputs/swe_moving_tank/issue43_eps_physical_smoke_mpi${N}"
  LOG="${ROOT}.log"
  SCRIMP_DAE_ALGEBRAIC_BACKEND=sparse \
  SCRIMP_DAE_RANK_REDUCED_REFERENCE=0 \
  SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED=1 \
  SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps \
  SCRIMP_DAE_RANK_EPS_SHIFT=1e-4 \
  SCRIMP_DAE_RANK_ALGEBRAIC_RATE_SOLVER=bordered_mumps \
  timeout --signal=TERM --kill-after=10s 900s \
    mpiexec -n "$N" python -u sandbox/probe_issue43_physical_mpi.py \
    --output-root "$ROOT" > "$LOG" 2>&1
  RC=$?
  echo "MPI=$N exit=$RC"
  grep -E 'ISSUE43_|PASS_|ERROR|Traceback' "$LOG" | tail -n 50
  if [ "$RC" -ne 0 ]; then tail -n 60 "$LOG"; break; fi
done
```

No integration into master, release, or GitHub Actions. Keep issue
#43 open while physical MPI2/4, full reporting MPI safety, direct/PFEM
viscous parity and generic shift selection are unresolved.

## 9 December 2026 — physical direct EPS bordered MPI 1/2/4 solver PASS; saved FE parity probe

The user's native `sandbox/probe_issue43_physical_mpi.py`
**passed** in all MPI=1, MPI=2 and MPI=4 for the real
658-DOF inviscid moving-tank GetFEM model, with the same
`CG2/CG2`, `Q9`, `h=0.025`, `nu=0`, `direct` viscosity form,
BDF `dt=0.0005` and `T=0.002`. The rank-local folders
prevented shared saved-data writers from racing. The physical model,
DAE/KKT/IFunction and BDF integrator tolerances were unchanged.

All three experiments qualified:

| Item | MPI=1 | MPI=2 | MPI=4 |
|---|---:|---:|---:|
| Jaa algebraic size | 332 | 332 | 332 |
| Real nullity | 2 | 2 | 2 |
| First nonzero singular value | 0.00268288564 | 0.00268288564 | 0.00268288564 |
| Max certified EPS null-vector residual | 4.36701806e-14 | 1.29961134e-14 | 1.98123719e-14 |
| Reduced KKT size | 328 | 328 | 328 |
| Reduced KKT residual | 1.93154507e-14 | 1.91864982e-14 | 2.47124033e-14 |
| Max native initial full residual | 8.01531127e-13 | 7.95340931e-13 | 7.95363601e-13 |
| Max initial differentiated-constraint residual | 3.80858473e-15 | 4.22468541e-14 | 4.04199909e-14 |
| Max final initial algebraic residual | 8.01298307e-13 | 7.95109480e-13 | 7.94979180e-13 |

Every physical run accepted exactly 4 BDF steps (5 saved
states, final time `0.002`) with **zero rejected steps and zero
nonlinear-solver failures**; logs show 14 nonlinear and 14 linear
iterations. All three printed `PASS_ISSUE43_PHYSICAL_MPI_SOLVER`.
No physical MPI2/4 mass, wall, full FE field, energy ledger or
trajectory parity with the serial-reference saved results has been
certified *yet*. The user-supplied ZIP contains only rank-local
mesh/log directories and not FE state snapshots; the original
in-memory probe did not archive these.

### Research-only independent physical MPI FE coefficient parity

Updated `sandbox/probe_issue43_physical_mpi.py`
(commits `f965da6`, `e7b9dd3`) optionally reads a previously
**qualified** MPI=1 `native_states.npz` as a reference using
`--reference-state-file`. All processes still solve independently
with GetFEM/PETSc; after the accepted solve, the probe checks the
full shape/finite values of the locally replicated FE coefficient
trajectories (5 states, 658 DOFs), quantifies full-array MPI
rank spread using only reductions on **diagnostic state arrays**,
checks accepted-time agreement, and checks every DOF at every
accepted time against the MPI=1 reference at explicit research
`atol=rtol=1e-9`. These parity criteria are independent
diagnostics and do not relax any DAE, KKT, solver or physics gate.
The probe now writes **only on rank 0** a single archived
`native_states_rank0.npz` and `mpi_parity_report.json` in the
top-level fresh output directory. It does not write or gather
distributed FE matrices or EPS eigenvectors.

Offline regression `tests/test_issue43_physical_state_parity.py`
(`5d2d331`) covers exact/roundoff agreement, single-DOF drift
rejection, mismatched time grids, wrong DOF count, nonfinite
fields and invalid temporal order.

**None of the new parity checks has run natively yet.** The next
local user gate is:

```bash
cd /work
python -m py_compile sandbox/probe_issue43_physical_mpi.py \
  tests/test_issue43_physical_state_parity.py
python tests/test_issue43_physical_state_parity.py
REF=sandbox/outputs/swe_moving_tank/issue43_eps_bordered_physical_mpi1/native/native_states.npz
test -f "$REF"
for N in 1 2 4; do
  ROOT="sandbox/outputs/swe_moving_tank/issue43_eps_physical_parity_mpi${N}"
  LOG="${ROOT}.log"
  SCRIMP_DAE_ALGEBRAIC_BACKEND=sparse \
  SCRIMP_DAE_RANK_REDUCED_REFERENCE=0 \
  SCRIMP_DAE_RANK_REDUCED_DISTRIBUTED=1 \
  SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps \
  SCRIMP_DAE_RANK_EPS_SHIFT=1e-4 \
  SCRIMP_DAE_RANK_ALGEBRAIC_RATE_SOLVER=bordered_mumps \
  timeout --signal=TERM --kill-after=10s 900s \
    mpiexec -n "$N" python -u sandbox/probe_issue43_physical_mpi.py \
    --output-root "$ROOT" --reference-state-file "$REF" \
    > "$LOG" 2>&1
  RC=$?
  echo "MPI=$N exit=$RC"
  grep -E 'ISSUE43_|PASS_|ERROR|Traceback' "$LOG" | tail -n 40
  if [ "$RC" -ne 0 ]; then tail -n 60 "$LOG"; break; fi
done
```

A passing FE coefficient parity test is **not the same as
independently recomputing** the original GetFEM energy/mass/wall
diagnostics under parallel output. That remains an additional
separate gate, as do an automatically chosen spectral shift,
direct-vs-PFEM viscous/nonviscous parities, negative cases and
potential scaling/performance measurements. Keep #43 OPEN;
research branch only, `[skip ci]`, no master/release changes.

## 9 December 2026 — physical FE coefficients MPI 1/2/4 reference parity PASS; avoid duplicated trajectory writers

The user's native `sandbox/probe_issue43_physical_mpi.py`
reference-parity runs **all passed**, after source-only tests 6/6 PASS.
Every run used the same original accepted MPI=1 native BDF FE
trajectory as its reference, and all 658 genuine FE coefficients
at all 5 accepted states were checked (3,290 numbers/run).

| Native control | MPI=1 | MPI=2 | MPI=4 |
|---|---:|---:|---:|
| Original DAE + EPS + bordered KKT + BDF | PASS | PASS | PASS |
| MPI rank-to-rank state replicas | bitwise identical | bitwise identical | bitwise identical |
| Maximum absolute FE coefficient delta vs MPI1 | 0 | 7.27595761e-12 | 1.26234578e-11 |
| Maximum scaled delta, denominator max(1,abs(ref)) | 0 | 6.44352627e-12 | 1.26234578e-11 |
| Native accepted time arrays | 5 | 5 | 5 |
| FE reference parity gate (diagnostic atol=rtol=1e-9) | PASS | PASS | PASS |

User's uploaded ZIP was inspected independently: it contains all
three `mpi_parity_report.json` files and the 3 historical
`native_states_rank0.npz` snapshots. Comparing the archived MPI2/MPI4
arrays to the MPI1 snapshot directly reproduces the logged maximum
FE differences. The full independent physical energy/mass/wall
integrals on MPI2/4 have *not* been recomputed; this is a strict
FE-coefficient parity result, not a proof of separate wall loads.

### Artifact reuse and avoiding duplicate implementations

The SCRIMP core already owns the accepted state history as
`DPHS.solution['t']` and `DPHS.solution['z']` in the
`SCRIMP_TRAJECTORY_BACKEND=memory` mode.
It **also** has a `SCRIMP_TRAJECTORY_BACKEND=async_binary`
distributed trajectory system with a separate writer/manifest
for large runs, but it requires that dedicated writer process.
`DPHS.save_checkpoint()` is a *single accepted final-state cold
restart* currently restricted to TSCN, **not** a BDF full
trajectory exporter; it must not be used or extended ad hoc for
this BDF test.

The original tank driver already saves a standard
`native_states.npz` with `time` and complete FE `z`, and has
existing methods `sample_solution`, `export_report`,
`native_energy_and_walls`, `write_csv` and
`sandbox/swe_moving_tank_tests.py --check-output`.
The physical MPI parity probe had needlessly duplicated the
`np.savez_compressed` call under a second filename,
`native_states_rank0.npz`. Research-only refactor
`dacc5d1` simply extracts the **existing driver’s writer**
as `save_native_states(path,times,states)`; it keeps
exactly the same original NPZ keys (`time`, `z`), adds
shape/finite/monotonic validation and refuses overwrite.
`aeccfef` switches the MPI probe to call the same writer
**from rank0 only**, now with the established name
`native_states.npz`. Regression `a32e291` extends the
existing source-only parity test with archive-schema, list/ndarray,
invalid-input, no-overwrite and one-writer guards.
No core archive subsystem, checkpoint system or new physical
output pipeline has been added; the source-only archive refactor
is **not yet natively executed**, but previously qualified
physics/spectral/DAE procedures are untouched.

The old files already produced as `native_states_rank0.npz`
remain immutable valid evidence and should **not** be overwritten
or renamed. Subsequent physical research probes will use the
standard `native_states.npz` output. More complete native physical
mass/energy/wall diagnostics should **reuse the existing tank
driver functions**, with a controlled MPI rank0 writer, not a
second independent implementation. If large trajectory archives
become necessary, use the existing core async-binary writer.

Next local gate need not repeat physical MPI solves for an export
refactor: `python -m py_compile sandbox/swe_moving_tank_scrimp.py sandbox/probe_issue43_physical_mpi.py tests/test_issue43_physical_state_parity.py`
and `python tests/test_issue43_physical_state_parity.py`.
Full MPI2/4 physical diagnostic recomputation, PFEM (nu=0 and nu>0),
a spectral-shift policy and eventually one stable spectral engine
are still open. Keep issue #43 open; only research branch,
`[skip ci]`; no master, release, or GitHub Actions changes.

## 9 December 2026 — MPI FE parity completed; lazy Interval mesh output and integration decision

The user reran the source-only parity and unified native-state archive
regressions: **11/11 PASS**, including roundtrip NPZ `time,z`,
list/ndarray inputs, invalid data and no overwrite. The user's
native physical MPI parity runs also passed under MPI=1/2/4:
full accepted FE replicas were bitwise identical *within* each MPI
run, and the maximum full FE coefficient difference versus the
qualified serial `native_states.npz` was 0, 7.27595761e-12 and
1.26234578e-11, respectively, over 5 x 658 accepted coefficients.
All native DAE/BDF gates were previously accepted.

### Avoiding useless `rank_00X/mesh` folders

The existing tank driver created these folders via
`sys.get_output_path("mesh",create=True)` before constructing
an `Interval` GetFEM mesh **entirely in memory**. No `.msh`
file is written for this geometry. The user-supplied MPI ZIP
contains empty `rank_00X/mesh/` directory entries.

Research-only `4686e4b` changes the driver's
`set_tank_domain()` call to
`sys.get_output_path("mesh",create=False)`. Existing SCRIMP
`example_output.output_folder` is lazy when `create=False`;
`scrimp.utils.mesh.Interval` never calls the file-based
`_mesh_file()`, while Gmsh-based geometries still create a
folder when an actual `.msh` is needed. No mesh/FE/solver
mathematics changes. The test is added to the **existing**
`tests/test_issue43_physical_state_parity.py` in
`d72c2e5`, avoiding a new test harness. These *two new
tests* are pending native execution; the previous 11 tests
passed before the added mesh checks. Do not remove or
overwrite previously saved scientific evidence.

### Integration decision — generic core versus research driver

Research branch `research/sloshing-tank` already contains an
**opt-in** generic SCRIMP algebraic initializer:
`rank_reduced_distributed.py`,
`rank_reduced_hermitian_eps.py`,
`rank_reduced_algebraic_bordered.py`, connected through
`sparse_index_reduced_dae.py`. The user independently
qualified the MPI1/2/4 synthetic nullities 0,1,2, nonnormal
matrices, incompatible RHS rejection, the actual 658-DOF
inviscid physical DAE/BDF solve, and full FE trajectory parity.
The original DAE/KKT/IFunction and BDF thresholds were unchanged.

A direct comparison with `master` confirms the **three
new generic modules are not present on `master`**. Do not
merge the *entire* research branch: it contains an independent
moving-tank experimental physical driver and unrelated research
scaffolding, explicitly out of SCRIMP's distribution scope.

**Ready for an isolated, opt-in generic integration candidate**
after focused local regression, without any tank files.
**NOT yet qualified as a universal default**, because:
(1) `SCRIMP_DAE_RANK_EPS_SHIFT` remains mandatory; there is no
model-independent automatic shift or robust fail-closed
fallback;
(2) bounded interior-EPS spectral completeness is a numerical
criterion and requires further adversarial tests
(near-cutoff, clustered singular values, nullity exceeding cap,
non-normal scaling and small/large FE layouts);
(3) generic nonlinear/index-1 and qualified index-2,
time-dependent, varying mesh/order cases must be tested with
the existing SCRIMP DAE suite on MPI 1/2/4, with baseline
non-regressions. A code-path-only source test is not a native
solver qualification;
(4) simplify experimental SVD/LSQR routing only after the
single EPS-based algorithm has the above production behavior.

The direct-versus-PFEM viscous/nonviscous *tank* comparisons
and full physical MPI wall/energy reports remain separate
research qualification objectives; they are not prerequisites
for making an explicitly experimental **model-independent**
core API available, but are desirable before claiming
universal physical validation.

Continue qualification locally, not through GitHub Actions;
keep #43 open; preserve `master`, releases and the documented
separation between generic SCRIMP algorithms and the ongoing
sloshing-tank research.

## 2026-12-09 — request count vs algebraic degrees and PFEM eigentolerance control

The user correctly questioned why EPS prints `requested=6` when the PFEM
dissipative port adds 2 x 40 DG1 algebraic DOFs. **These quantities
are different.** The 80 extra algebraic equations are the independent
flow and constitutive port relations; they increase Jaa's order from
92 to 172 but do *not* necessarily increase its rank deficiency.
Both viscous direct and PFEM (for this mesh/physics) have numerical
Jaa nullity 2. Hence H(Jaa)=[0 A; A.T 0] has *four* zero eigenmodes,
while six requested eigenpairs allow inspection of a nonzero spectral
boundary. The prototype's `_eps_requested_sizes(n,cap)` initializes
`nev=6`, then geometrically increases up to `2*cap+2`; current
default `SCRIMP_DAE_RANK_NULLITY_CAP=8` implies up to 18 eigenpairs.
This is a numerical search heuristic, **not an assumed number of
hidden constraints**, not hard-coded to DG DOFs or tank physics. EPS
may report more converged eigenpairs than requested (`7` vs `6`).
An unresolved or over-cap nullity must continue to be rejected,
not interpreted as rank zero.

The user's subsequent *PFEM only* native test requested a stricter
spectral convergence tolerance via
`PETSC_OPTIONS="-scrimp_dae_rank_hermitian_eps_tol 1e-14 ..."`,
but produced numerically **identical** metrics:
`nullity=2, gap=3.45237807e-05,
null_max_defect=1.8847123e-10,
original KKT=1.744771682354e-10,
original DAE ||F_a||=1.74484864e-10
(target=1e-11), tangency=4.32263275e-11`.
No PFEM BDF states were accepted. The prior diagnostics did not
record the *effective* EPS tolerance, so it remains unresolved
whether `PETSC_OPTIONS` reached the actual SLEPc EPS context or
the original operator residual simply stagnates despite tighter
transformed-eigensolver convergence. Do **not** assume an EPS tol
change improves original-kernel residuals; keep existing original
DAE and rank acceptance thresholds unchanged.

Research-only `5972d04` records
`eps.getTolerances()` **after** `eps.setFromOptions()` in the
existing EPS `attempts` diagnostic (no spectral algorithm changes).
Research-only `f65b1f9` computes and prints
`||Jaa*(V*eta)||_2` for the *actual* distributed rank-reduced KKT
reaction correction, plus `||eta||`, `||V*eta||`, and original
algebraic-rate residual **before** the caller's final nonlinear
IFunction verification. This disambiguates numerical-kernel
leakage from a separate projection/nonlinear defect without
relaxing any original criterion, applying a new PFEM-specific
method, or duplicating save logic.

Next local gate: source-only compile existing changed modules,
then rerun **only PFEM** in a fresh output directory with otherwise
identical physical model/FE/BDF/DAE settings and the experimental
shift `2e-6`, SLEPc option tol=1e-14. Read
`ISSUE43_EPS_SPECTRAL` to confirm `effective_tol=1e-14` and
`ISSUE43_EPS_REACTION` to compare original Jaa reaction leakage
against final `||F_a||`. If leak tracks `1.7448e-10`, focus on
generic kernel polishing / reaction correction. If not, diagnose
remaining original algebraic projection and nonlinear IFunction.
No new physics model or numerical relaxation is indicated.
#43 OPEN; research branch only; no master/release/CI changes.

## 2026-12-09 — measured PFEM reaction leakage and explicit eigensolver tolerance

The user's native standalone PFEM diagnostic at `nu=0.001`,
`CG2/CG2-DG1 h=0.1 Q9`, `MPI=1`, explicit Hermitian-EPS
shift `2e-6` now **identifies the direct cause of the failed
original algebraic state accuracy**. The unchanged historical
rank cutoff and original KKT/IFunction gates reject this correctly:

```text
ISSUE43_EPS_SPECTRAL nullity=2 Jaa_size=172
    gap=3.45237807e-05
    null_max_defect=1.8847123e-10
    attempts=[{requested:6, converged:7, reason:1, iterations:6,
               effective_tol:1e-12, effective_max_it:3000}]
ISSUE43_EPS_REDUCED_KKT size=88 residual=3.83924075e-14
ISSUE43_EPS_REACTION eta_l2=1.17011762
    correction_l2=1.17011762
    original_Jaa_correction_l2=1.7443953e-10
    algebraic_rate_residual_l2=5.41868615e-15
SPARSE DAE augmented KKT residual: 1.744771682354e-10
InconsistentDAEInitialData:
    ||F||=1.74486907e-10,
    ||F_a||=1.74484864e-10,
    ||dot F_a||=4.32263275e-11
```

Measured `||Jaa*V*eta||=1.7443953e-10` is **99.97%**
of the magnitude of the final `||F_a||=1.74484864e-10`.
This numerically isolates the dominant culprit: adding
`V*eta` to the algebraic state in the original differentiated
KKT gives an *approximately* zero right-kernel reaction whose
original Jaa residual is insufficient for SCRIMP's strict
`1e-11` algebraic initial state target. This is separate from
the algebraic **rate** reconstruction, whose original defect is
`5.42e-15`, and the reduced KKT solve, whose residual is
`3.84e-14`. The magnitudes alone do not prove exact vector
identity or exclude smaller nonlinear remainders.

Crucially, `eps.getTolerances()` reveals that
`PETSC_OPTIONS="-scrimp_dae_rank_hermitian_eps_tol 1e-14"`
**was not applied** to the in-process SLEPc EPS; effective
tolerance stayed at the source's `1e-12`. Repeating the same
source configuration could not test whether a smaller iterative
EPS tolerance gives improved original Jaa null vectors.

Research-only `dc458c9` adds a bounded, explicit
`SCRIMP_DAE_RANK_EPS_TOL` (range `[1e-16,1e-10]`,
default unchanged `1e-12`). The EPS instance uses this directly,
calls `setFromOptions()`, and verifies that the **effective
tol** equals the explicitly requested value after all overrides;
conflicting PETSc options fail closed. No spectral shift, cap,
KKT/DAE error tolerance, physical equation or FE model is changed.
Research-only `2d9abd5` extends the **existing source-only EPS
tests** with override/default/invalid-value validation. New
code has not run natively yet.

Next focused local run (without duplicating direct):
first `python -m py_compile scrimp/utils/rank_reduced_hermitian_eps.py
tests/test_issue43_hermitian_eps_engine.py`, then
`python tests/test_issue43_hermitian_eps_engine.py`.
Execute **only** the existing physical `--viscosity-form pfem`
driver with the same model, same shift `2e-6`,
`SCRIMP_DAE_RANK_EPS_TOL=1e-14`, and standard
`SCRIMP_DAE_RANK_ALGEBRAIC_RATE_SOLVER=bordered_mumps`
in a fresh output directory; do not rely on `PETSC_OPTIONS`.
Look for `attempts=[...,effective_tol:1e-14]`,
`ISSUE43_EPS_REACTION` and unchanged original IFunction
certificates. **If nullspace residual still stagnates**, the
proper next *generic* numerical step is to polish the right and
left null vectors *before forming the reduced KKT* using the
already-existing distributed PETSc/MUMPS bordered infrastructure
and re-certify the actual original null residual and complete
original KKT/IFunction. Do not patch the algebraic state after
the solve without updating the full KKT, and do not relax
`accuracy_target=1e-11` just to make PFEM pass.

The default EPS `nev=6` is an initial bounded *eigenpair
request*, not an assumption of six constraints; under the
observed PFEM nullity 2, the Hermitian augmented operator has
four zero eigenmodes. #43 OPEN; no Actions, master or release changes.

## 9 Dec 2026 — strict PFEM nullspace polishing staged

The user's native PFEM 1e-14 **effective** EPS tolerance now confirms
`effective_tol=1e-14`, but original nullspace and final DAE defects
did **not** improve. Key measurements are unchanged:
`max||Jaa*V||=1.8847123e-10`,
`||Jaa*(V*eta)||=1.7443953e-10`,
`||eta||=1.17011762`,
`||F_a||=1.74484864e-10 > 1e-11`, while
`||K_reduced*x-b||=3.83924075e-14` and
the algebraic **rate** reconstruction defect is `5.41868615e-15`.
No PFEM accepted BDF state exists yet.
The natural immediate task is to improve the basis accuracy, not the
rank cut-off, KKT accuracy threshold or physical viscosity.

**New, unqualified research-only optional path**:
`SCRIMP_DAE_RANK_NULL_POLISH=1`, available only when
`SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps` is selected, refines both
left/right null bases before **forming** the reduced KKT.
The default remains unchanged (`NULL_POLISH=0`). The operation
uses the **same distributed bordered PETSc/MUMPS infrastructure**
already used for algebraic rate reconstruction:

```text
B = [ Jaa  W ]
    [ V.T   0 ]
B   [v_i;mu_i] = [0;e_i]
B.T [w_i;nu_i] = [0;e_i].
```

With a full-rank border, these recover the true right/left null
subspaces even if the original SLEPc bases are slightly inaccurate;
`KSP.solveTranspose()` reuses MUMPS's *single* LU factorization
for the left basis. Note: this is a non-conjugated transpose,
appropriate for our original *real* algebraic operators in a PETSc
complex-scalar build. The existing two-pass distributed
orthonormalization and **original** `Jaa*v` /
`Jaa.T*w` tests are rerun before the reduced KKT.
An optional polishing attempt must improve or preserve the original
defects and meet an initial research target
`max||Jaa*V||,max||Jaa.T*W|| <= 1e-11`; otherwise it
fails closed. Original full augmented KKT/IFunction and BDF
acceptance remains untouched. For regular `Jaa` (nullity zero),
the polishing operation is a no-op.

The original border assembler, MUMPS solver factory and distributed
block extraction are now shared by the **existing** rate
reconstruction and kernel polishing in
`scrimp/utils/rank_reduced_algebraic_bordered.py`, rather than
implementing a second border solver. This internal refactor is
only on `research/sloshing-tank`:
`74ea69f` (reuse builder and implement left/right polishing),
`4110e8d` (opt-in before KKT, `ISSUE43_EPS_POLISH` log),
`d89cb1e` and `530d5fe` (native regression on distinct
left/right kernels), `b3af6e5` (PFEM-like small
`3.45237807e-05` positive gap and spurious ~1e-10 null
defects). **Not yet executed in a native PETSc/SLEPc container.**

Local qualifications should proceed **in order**:
1. `py_compile` the two modified SCRIMP modules and the extended
   existing `tests/test_issue43_algebraic_bordered.py`.
2. Run `tests/test_issue43_algebraic_bordered.py` with MPI=1,
   then MPI=2 and 4 (all existing rate and new polishing cases).
3. Re-run the existing integrated synthetic KKT native smoke
   with `SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps`,
   shift `0.1`, and `SCRIMP_DAE_RANK_NULL_POLISH=1`
   for MPI 1,2,4, stopping on first failure.
4. Only then run the **PFEM-only** physical case in a fresh
   output dir with original parameters, shift `2e-6`,
   effective EPS tol `1e-14`, and null polishing enabled.
   Inspect `ISSUE43_EPS_POLISH`, `ISSUE43_EPS_REACTION`,
   original `||F_a||`, `||dot F_a||` and BDF status.
   Use the existing saved-solution checker only after a PASS.

Do not assert that physical PFEM or the polishing path passes
until native evidence exists. No extra physical driver,
checkpoint/archive format, Actions, master or release changes.
The general automatic spectral-shift policy and broader
model-independent DAE qualification remain open gates for a
future default algorithm.

### Numerical refinement guard added before local tests

Research-only `15f376f` makes the opt-in
`SCRIMP_DAE_RANK_NULL_POLISH=1` **skip any LU polishing**
when the already-certified maximum original Jaa left/right
null defect is `<=1e-12`; such bases remain byte-for-byte
untouched, preserving the existing qualified synthetic and
inviscid MPI trajectory behavior. When the original defect
exceeds `1e-12` (as for PFEM's `1.8847123e-10`),
the shared bordered MUMPS polishing runs and must pass the
original independent absolute `1e-11` null certificate.
Log `ISSUE43_EPS_POLISH mode=already_precise|bordered_mumps`
distinguishes the cases.

Research-only `ed78b3a` extends the **existing** source-only
Hermitian-EPS tests to assert that this feature is opt-in,
uses PETSc/MUMPS's *shared* border assembler, reuses
`KSP.solveTranspose()`, keeps the original unpolished default,
and re-certifies the original A/A.T. The source-only suite
now has 6 tests; the native `tests/test_issue43_algebraic_bordered.py`
suite has 7 tests per rank (original 4 plus nonnormal polishing,
PFEM-like small-gap polishing, and nullity-zero no-op).
All new tests and native PFEM results are **pending execution**.

Suggested native local order after pulling:
```bash
cd /work
python -m py_compile \
  scrimp/utils/rank_reduced_algebraic_bordered.py \
  scrimp/utils/rank_reduced_distributed.py \
  tests/test_issue43_algebraic_bordered.py \
  tests/test_issue43_hermitian_eps_engine.py
python tests/test_issue43_hermitian_eps_engine.py
for N in 1 2 4; do
  mpiexec -n "$N" python tests/test_issue43_algebraic_bordered.py || break
done
```
Only after these tests, rerun the previous 9 integrated
synthetic EPS KKT cases with polishing enabled, then
the standard **PFEM-only** viscous `CG2/CG2-DG1 h=0.1 Q9`,
`nu=0.001`, `BDF dt=0.002 T=0.04` case in a
fresh directory. The goal is `ISSUE43_EPS_POLISH
mode=bordered_mumps` with reduced
`||Jaa*V*eta||` and full native `||F_a||<=1e-11`,
without modifying any DAE, rank, physics or power gates.

## 9 Dec 2026 — native bordered null polishing MPI1/2/4 PASS

User's container tests after source compile: **6/6 offline EPS-engine
source guards PASS**. Native `tests/test_issue43_algebraic_bordered.py`
**7/7 PASS per MPI=1, MPI=2 and MPI=4**: historical bordered algebraic
rate cases (including rank0, nonnormal and incompatible RHS rejection),
plus three new tests of opt-in kernel polishing.

Both original-left and original-right kernel defects on the *original*
PETSc operator decreased as follows, identically in all three MPI
sizes:
- nonnormal distinct left/right spaces: `3.000e-07` to `1.110e-16`;
- PFEM-like small-positive-gap nonnormal case:
  `1.726e-10` to `2.776e-17`;
- rank0 case: no-op.

The integrated native `tests/test_rank_reduced_distributed.py
--native-smoke` with `SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps`,
`SCRIMP_DAE_RANK_EPS_SHIFT=0.1` and
`SCRIMP_DAE_RANK_NULL_POLISH=1` also **PASS 3/3 synthetic
original augmented-KKT scenarios on EACH of MPI=1/2/4**.

| Scenario | MPI1 original KKT residual | MPI2 | MPI4 |
|---|---:|---:|---:|
| Nullity 2 | 4.436705381e-16 | 7.516079375e-16 | 3.653648254e-16 |
| Nullity 0 | 8.441528768e-17 | 8.441528768e-17 | 8.441528768e-17 |
| Nullity 1 | 4.215742109e-14 | 9.453208419e-16 | 1.243623248e-14 |

The MPI2 nullity-1 example **actually triggered** the reused
bordered MUMPS refinement: original null defect
`1.55394807e-12` to `4.47545209e-16`,
bordered residual `4.99600361e-16`.
The other synthetic examples chose
`ISSUE43_EPS_POLISH mode=already_precise` and retained
already accurate EPS directions. The original-KKT gates
passed unchanged; no threshold or physical model changed.

**Next gate, NOT YET RUN:** the *real* viscous PFEM 258-DOF
physical driver at MPI=1, `h=0.1`, CG2/CG2-DG1, Q9,
`nu=0.001`, BDF `dt=0.002, T=0.04`, EPS shift
`2e-6` and effective EPS tolerance `1e-14`, with
`SCRIMP_DAE_RANK_NULL_POLISH=1`. Run only PFEM, in a
fresh directory, using the existing `sandbox/swe_moving_tank_scrimp.py`
and existing saved-output validation on success.
The decisive checks are ORIGINAL `Jaa` kernel residuals,
`Jaa*(V eta)` reaction leakage, final nonlinear `||F_a||`
<= unchanged `1e-11`, subsequent original IFunction,
accepted BDF steps and viscous power/energy diagnostics.
A synthetic PASS is **not** yet a physical PFEM PASS.
Keep #43 open; research branch only, `[skip ci]`; no Actions,
master, release or alternative save/export system.

## 9 Dec 2026 — native physical viscous PFEM with bordered polishing PASS

**The user ran the full real 258-DOF viscous PFEM shallow-water
moving tank under MPI=1** at h=0.1, CG2/CG2–DG1, Q9,
nu=0.001, BDF dt=0.002 until T=0.04, with the *existing*
`sandbox/swe_moving_tank_scrimp.py`, EPS shift=2e-6,
EPS effective tolerance=1e-14,
`SCRIMP_DAE_RANK_NULL_POLISH=1` and bordered MUMPS algebraic
rates. No original FE physics, rank, DAE, KKT, IFunction, BDF
or energy tolerance was changed.

Native unmodified original-operator certificates:
```text
ISSUE43_EPS_POLISH nullity=2 mode=bordered_mumps
  pre_null_max_defect=1.8847123e-10
  post_null_max_defect=7.48294351e-18
  bordered_max_defect=3.33280134e-16
ISSUE43_EPS_SPECTRAL Jaa_size=172 gap=3.45237807e-05
  shift=2e-06 effective_tol=1e-14
ISSUE43_EPS_REDUCED_KKT size=88 residual=5.20732129e-14
ISSUE43_EPS_REACTION eta_l2=1.17011762
  original_Jaa_correction_l2=0  [display precision]
  algebraic_rate_residual_l2=2.93927607e-15
SPARSE DAE augmented KKT residual=2.862692441528e-13
Algebraic DAE initial projection:
  true ||F_a||=2.56904819e-13
  accuracy goal=1e-11 accuracy_met=True passes=3
Steps: 20 (0 rejected, 0 Nonlinear solver failures)
Nonlinear iterations: 60, Linear iterations: 63
UNIFIED STATUS: PASS_NATIVE_SOLVE_WITH_DIAGNOSTICS
PASS_SAVED_NATIVE_SOLUTIONS ... cases=1
```

This changes the **previous genuine PFEM physical failure** at
`||F_a||=1.74484864e-10` into a genuine strict PASS at
`2.56904819e-13`. The improved original Jaa nullspace from
`1.8847123e-10` to `7.48294351e-18` removes the previously
measured dominant reaction leakage
`||Jaa*(V eta)||=1.7443953e-10`.
The reduced KKT and rate reconstruction remained accurate
throughout. The strict original PFEM algebraic state accuracy
goal (1e-11) was **not** relaxed. Hence this is strong native
evidence for the generic bordered basis-polishing mechanism.

Physical diagnostics: 21 saved states, relative mass drift
6.02221929e-16, total viscous loss 0.0023734228253292585 J,
maximum relative accepted-node energy ledger defect 4.77238e-8,
maximum relative wall speed 2.1684e-19 m/s, maximum dissipative
port constitutive-power identity defect 6.93889e-17 W,
and weak wall/momentum output as in the original driver.
The accepted-node energy ledger is not an exact internal-stage
PETSc TS energy identity; the full wetted tank wall force
remains unqualified.

### Independent archived-output parity with the PREVIOUS direct run

The previous user-uploaded
`issue43_eps_bordered_viscous_pfem_mpi1.zip` contains a
**successful viscous direct** run with full `direct/fields.npz`,
`direct/native_states.npz`, `direct/wall_energy_native.csv`,
`direct/metrics.json`, before its PFEM half failed. The new
`issue43_pfem_polished_mpi1.zip` contains the qualified new
PFEM `native/fields.npz`, `native/native_states.npz`,
`native/wall_energy_native.csv` and machine-readable reports.

The assistant independently inspected **both supplied archives**.
Physical constants, mesh h=0.1, CG2/CG2, Q9, BDF dt=0.002,
T=0.04, 21 time samples and 121 visualization xi coordinates
**match exactly**. Comparing every archived **sampled field
and scalar** at all saved nodes gives:
- max |h_direct - h_pfem| = 2.44249065418e-15 m
- max |urel_direct - urel_pfem| = 9.93476134692e-15 m/s
- max |D_direct - D_pfem| = 2.54126824835e-17 m
- max |theta_direct - theta_pfem| = 1.73472347598e-18 rad
- max |omega_direct - omega_pfem| = 5.55111512313e-17 rad/s
- max |H_direct - H_pfem|, including true FE-integrated
  wall-energy table, = 1.09139364213e-11 J
- max |P_diss_gradient_direct - P_diss_gradient_pfem|
  = 3.94129173742e-15 W
- max |Yweak_sum_direct - Yweak_sum_pfem|
  = 5.02355934628e-11 N
- cumulative viscous losses
  0.0023734228253292685 J (direct) vs
  0.0023734228253292585 J (pfem), delta ~1e-17 J.
Every common numeric array of `fields.npz` matches
`np.allclose(rtol=2e-6,atol=1e-8)`, often much tighter.

**Careful qualification boundary:** These are actual archived
sampled physical fields/scalars and FE-integrated wall/energy
diagnostics, *not yet* a fresh complete 2-model
`--compare-pfem` native FE-coefficient parity run.
The two `native_states.npz` contain different full state
widths (178 vs 258 DOFs) and cannot be compared elementwise
without extracting corresponding GetFEM variables. The
existing `compare_native_fe_fields` in the research driver
correctly does that when both in-memory models are available.
Do not invent a new duplicate field extractor/saver or
overstate the archived comparison as an official joint gate.
Likewise, PFEM **MPI2/4** and a generic automatic EPS spectral
shift remain unqualified. Preserve both archives and their
provenance and issue #43 remains OPEN; all research work stays
out of master/releases until the generic integration gates pass.

## 9 Dec 2026 — joint direct/PFEM native FE parity formally PASS

The user ran the **already existing** full
`sandbox/swe_moving_tank_scrimp.py --compare-pfem --wall-audit`
with MPI=1, real viscous `nu=0.001`, `h=0.1`,
CG2/CG2–DG1, Q9, BDF `dt=0.002, T=0.04`,
and opt-in distributed sparse EPS shift `2e-6`,
effective EPS tolerance `1e-14`, bordered MUMPS algebraic
rates and `SCRIMP_DAE_RANK_NULL_POLISH=1`.
**Both independent GetFEM models solve successfully:**
20 BDF steps accepted, zero rejected, zero nonlinear failures;
21 accepted physical states each.

**Strict DAE/linear-solver evidence:**

| Item | Direct | PFEM |
|---|---:|---:|
| Total original GetFEM DOFs | 178 | 258 |
| Jaa order | 92 | 172 |
| Nullity of Jaa | 2 | 2 |
| Original maximum EPS null defect | 3.71145093e-14 | 1.8847123e-10 |
| Polishing mode | already_precise | bordered_mumps |
| Final original null defect | 3.71145093e-14 | 7.48294351e-18 |
| Reduced KKT size | 88 | 88 |
| Reduced-KKT defect | 4.73054229e-14 | 5.20732129e-14 |
| Original augmented KKT defect | 2.73890846e-13 | 2.86269244e-13 |
| Original algebraic initial state defect | 2.69917014e-13 | 2.56904819e-13 |
| Original algebraic accuracy target | 1e-11 | 1e-11 |

Both formalisms preserve the original DAE and PETSc TS acceptance
criteria. No artificial tolerances, physics, or approximation
changes. The 80 DG1 port DOFs increase the algebraic block size
but not the nullity.

**Official in-memory FE-coefficient parity gate now PASSES.**
The uploaded `issue43_viscous_pfem_direct_final_parity.zip` was
read directly; its `report.json` contains:
```text
status = PASS_PFEM_DIRECT_PARITY_AND_WALL_DIAGNOSTICS
problems = []
field_parity:
  alpha_h max_abs=2.6645352591003757e-15
          max_relative=1.7763957444053533e-15 pass=True
  alpha_u max_abs=5.339728659237153e-12
          max_relative=4.737929139624333e-12 pass=True
scalar_parity:
  max_abs D=5.2909066017292616e-17 m
  max_abs theta=8.673617379884035e-19 rad
  max_abs omega=8.326672684688674e-17 rad/s
energy_max_abs_parity_J=1.0913936421275139e-11
wall_sum_max_abs_parity_N=3.246741764328931e-11
```
An independent `sandbox/swe_moving_tank_tests.py
--check-output` returned:
`PASS_SAVED_NATIVE_SOLUTIONS ... cases=2`.
Both full serial archives are present with native accepted
FE state arrays: direct (21,178), PFEM (21,258), same time grid.
Raw complete coefficient arrays MUST NOT be compared elementwise
across the different FE layouts; the existing
`compare_native_fe_fields` correctly extracts matching physical
GetFEM variables instead. The direct-vs-PFEM formal parity at
this mesh/physics/time configuration is now **QUALIFIED**.

The existing driver reminds us that the accepted-state energy
ledger is based on time trapezoids, not actual internal PETSc
TS-stage derivatives, and that complete wall force/torque remains
an independent research question. These limits are unrelated to
the new DAE initializer itself.

### Next local physical MPI gate uses existing research probe

The prior `sandbox/probe_issue43_physical_mpi.py` already
verified the **inviscid direct** physical native DAE+BDF full FE
parity at MPI1/2/4. It was limited by hardcoded
`viscosity_form="direct"`, `nu=0`, `h=0.025`,
`dt=0.0005, T=0.002`, and 658/332/328 fixed counts.

Research-only `7f4e19e` now allows the *same* probe to select
`--viscosity-form direct|pfem`, `--nu`,
`--mesh-size`, `--dt`, `--final-time`, leaving
the historical inviscid direct defaults unchanged and keeping
the same physical `create_scrimp_system`, BDF, degree2/Q9,
native `DPHS.solution`, canonical `save_native_states`
and original strict DAE/KKT acceptance. The expected KKT
dimension is now checked against the actual native
differential DOFs plus the independently verified hidden
nullity 2, rather than a hardcoded 328; full saved FE state
shape is checked from native `init['dofs']` and the serial
reference NPZ. The `PFEM` path also verifies that nullspace
polishing was explicitly enabled. Only rank0 creates
`native_states.npz` and `mpi_parity_report.json`, with
rank-local working folders and no spurious `mesh/` paths.

The existing offline `tests/test_issue43_physical_state_parity.py`
was extended in research-only `b520486` to guard the reused
PFEM-capable source and actual 21x258 accepted-state comparison
without introducing new serializers or drivers.

**New MPI PFEM probe change NOT YET run natively.** Next:
1. `py_compile` the updated MPI probe and existing offline test.
2. Run `tests/test_issue43_physical_state_parity.py`.
3. Reuse this joint run's qualified serial reference
`sandbox/outputs/swe_moving_tank/issue43_viscous_pfem_direct_final_parity/pfem/native_states.npz`
to compare full PFEM 258-DOF trajectories at MPI=2 and 4.
   Same EPS `shift=2e-6`, `tol=1e-14`, `null_polish=1`,
   bordered MUMPS; keep original physical model/FE/BDF and
   independent original DAE gate unchanged. Each MPI run must
   use a **fresh output root** and cease on first failure.
4. Only after that, broader generic DAE regressions and
   an automatic robust spectral-shift selection for a production
   default. The physical wall-force and PETSc stage-energy
   research remains separate.

Keep #43 OPEN; `research/sloshing-tank` only; no Actions,
master/release, or unrelated code changed.

## 9 Dec 2026 — physical viscous PFEM full accepted FE parity MPI1/2/4 PASS

The user natively reran the EXISTING rank-safe
`sandbox/probe_issue43_physical_mpi.py` with
`--viscosity-form pfem --nu 0.001 --mesh-size 0.1
--dt 0.002 --final-time 0.04`, directly comparing every
accepted full 258-DOF FE vector with the independently
qualified serial
`issue43_viscous_pfem_direct_final_parity/pfem/native_states.npz`.
All three MPI1/2/4 cases exited **0** and printed
`PASS_ISSUE43_PHYSICAL_MPI_SOLVER`,
`PASS_ISSUE43_PHYSICAL_MPI_FE_STATE_CONSISTENCY`,
and `PASS_ISSUE43_PHYSICAL_MPI_FE_REFERENCE_PARITY`.
The corresponding source-only tests passed **15/15**.

Original DAE/KKT and base-polishing qualification:

| Numeric diagnostic | MPI 1 | MPI 2 | MPI 4 |
|---|---:|---:|---:|
| Original full FE DOFs | 258 | 258 | 258 |
| Jaa order | 172 | 172 | 172 |
| Jaa nullity | 2 | 2 | 2 |
| Reduced KKT order | 88 | 88 | 88 |
| Original max null defect before polishing | 1.8847123e-10 | 1.4167105e-10 | 1.14718113e-10 |
| Original max null defect after polishing | 7.48294351e-18 | 1.83475546e-17 | 7.41175524e-18 |
| Bordered polish solve residual | 3.33280134e-16 | 4.48712701e-15 | 4.14983471e-16 |
| Reduced KKT residual | 5.20732129e-14 | 4.60419898e-14 | 5.00607303e-14 |
| Original complete initial DAE residual | 2.62129162e-13 | 2.81332013e-13 | 2.68647775e-13 |
| Original initial algebraic residual | 2.56904819e-13 | 2.77539489e-13 | 2.63751349e-13 |
| Original differentiated constraint residual | 1.1505817e-13 | 1.39934471e-14 | 1.94275417e-14 |
| BDF accepted steps | 20 | 20 | 20 |
| Rejected steps / nonlinear failures | 0 / 0 | 0 / 0 | 0 / 0 |
| Full FE coefficients in each trajectory | 21 x 258 | 21 x 258 | 21 x 258 |
| Max absolute DOF deviation vs serial | 0 | 2.90505397515517e-11 | 3.00724167789923e-11 |
| Full FE rank-to-rank replicas bitwise equal | yes | yes | yes |

The user supplied `issue43_pfem_polished_parity_mpi.zip`
with all three per-run `native_states.npz` and
`mpi_parity_report.json`, along with individual native
logs. This archive was independently opened and checked.
Each NPZ contains `time.shape=(21,)`, `z.shape=(21,258)`;
all accepted time arrays are exactly equal, and independently
recomputed complete per-DOF maximum differences match the
logged 2.9050539751551696e-11 / 3.0072416778992306e-11.
All JSON report statuses are
`PASS_SOLVER_AND_MPI_FE_REFERENCE_PARITY`, all rank-spread
values equal zero, no empty `rank_00X/mesh` folder occurs.
The original serial-reference parity criterion
`atol=rtol=1e-9` passes with considerable margin.

**Scope**: This certifies the real *viscous PFEM* original
DAE initial full/algebraic/tangency gates, EPS kernel extraction,
generic MUMPS left/right polishing, reduced/original KKT,
full accepted BDF FE coefficients, and MPI1/2/4 coefficient
parity for this particular mesh/physics/time configuration.
It also confirms the research-only output-folder cleanup
in actual MPI runs. The physically independent MPI2/4
mass/energy/viscous-port-power/wall diagnostic integrals were
**not** recomputed in these rank-safe solves; the original
viscous direct/PFEM energy/power/wall and GetFEM variable
coefficient parity were previously qualified jointly at MPI1.
Do not infer general model independence, arbitrary mesh/order
robustness or wall-force reconstruction from one physical case.

### Integration decision after real PFEM MPI PASS

The rank-reduced EPS / MUMPS bordered approach is now a
credible **generic opt-in integration candidate**. No more
moving-tank-specific numerical patches should be added merely
to prove the solver path. Next focus is:
(1) complete the model-independent EPS spectral target
selection (currently requires explicit
`SCRIMP_DAE_RANK_EPS_SHIFT`; fixed `1e-4` was demonstrably
unsuitable for PFEM's dense near-zero positive spectrum);
(2) run the pre-existing SCRIMP DAE suite on MPI1/2/4,
including regular, singular, linear/nonlinear and
other model families, under strict unchanged original
IFunction/KKT/rank gates;
(3) extract only generic SCRIMP core algorithms and tests
from `research/sloshing-tank` to an isolated branch from
`master`, without tank simulations/media and without
releasing unqualified default behavior;
(4) once qualified and documented, remove redundant
experimental SVD/LSQR routes in favor of a
single production-quality, fail-closed spectral route.
Those source integrations were NOT performed here.
Keep issue #43 OPEN, research commits `[skip ci]`, and
avoid GitHub Actions until a fully local-tested release
candidate exists.

## 9 Dec 2026 — opt-in automatic EPS shift selection (research only)

The two *genuine* tank viscosity configurations require different
manual Hermitian EPS target shifts for `H(Jaa)`: the previous
`nu=.001` model qualified with `SCRIMP_DAE_RANK_EPS_SHIFT=2e-6`,
while flat-rest `nu=.02` yielded a smallest **nonzero** Ritz
magnitude `1.771391626e-6` and the old target `2e-6`
**failed closed before BDF2**. A manual smaller
`shift=4e-7`, with strict `relative_cutoff=2e-11`,
subsequently qualified the real `nu=.02` smoke
(`Jaa=172`, nullity=2, positive gap `1.77139163e-6`,
KKT residual `9.68408475e-27`, original initial algebraic
residual `1.21557306e-12`, 44 accepted BDF steps,
0 rejections/solver failures, native mass/wall/energy tests,
PNG/GIF generation PASS). The smooth torque-driven tank
remains far from its `omega_target=.8 rad/s` after
`T=.08 s` (`omega_actual=.00472855`), as expected.

Instead of hardcoding a tank-specific target and/or silently
changing numerical-rank cutoff, an **explicit opt-in**
`SCRIMP_DAE_RANK_EPS_SHIFT=auto` has now been added to the
EXPERIMENTAL EPS rank solver on `research/sloshing-tank`.
The original explicit numeric behavior remains available
unchanged. No EPS shift is silently selected when this
environment variable is omitted.

Algorithm (bounded, model-independent):
1. Keep the existing rank threshold
   `rank_threshold=max(1e-13, relative_cutoff*||Jaa||_F)`
   and the existing cap `SCRIMP_DAE_RANK_NULLITY_CAP`;
   **never adjust either** to force a rank certificate.
2. Start the Hermitian EPS SINVERT target at
   `min(16*rank_threshold, ||Jaa||_F/4)`.
   Enumerate at most `2*cap+2` eigenpairs using the
   original (bounded) EPS search dimensions and original
   MUMPS shift-invert.
3. Accept ONLY if the original spectral-rank ambiguity
   band, Hermitian residuals, numerical rank certificate,
   **positive and negative gap** completeness,
   and independently realified left/right nullspace
   residual/orthonormality certificates all pass.
4. **Only** for an otherwise converged EPS whose full
   search failed the positive-gap completeness criterion,
   reduce the shift to
   `min(old_shift/2, observed_min_nonzero_Ritz_abs/4)`.
   Stop if it drops to `<=2*rank_threshold`;
   at most four shifts may be attempted.
   This smaller *automatic-only* nonzero target floor
   does not reinterpret any eigenvector as null or
   alter original KKT/DAE error gates.
5. On nonconvergence, eigenpair residual problems,
   unresolved rank near the cutoff, nullspace mismatch
   or exhausted attempts, **fail closed**. No forced
   integer nullity, fake vector, or dense fallback.

A machine-readable `hermitian_eps_shift_selection`
provenance field records
`mode=auto|manual`, initial/actual attempted shifts,
the observed gaps on incomplete attempts, and the
*unchanged rank threshold*. The rank-0 console reports
`ISSUE43_EPS_AUTO_SHIFT selected=... threshold=...
attempted=[...] gap=...`.
Existing `ISSUE43_EPS_SPECTRAL`, `ISSUE43_EPS_POLISH`,
`ISSUE43_EPS_REDUCED_KKT`, and strict original
`Algebraic DAE initial projection` checks remain mandatory.

Source-only unit tests are
`python tests/test_rank_reduced_hermitian_eps_auto.py`.
They exercise the observed high-viscosity gap, bounded
adaptive retry, strict unchanged cutoff, manual legacy gate,
and explicit failure on ambiguous or unresolved rank;
the existing `test_rank_reduced_distributed.py` continues
to test general rank and native synthetic nullity 0/1/2.

**Not yet natively qualified:** real high-viscosity
`--viscosity-form resistive_port` spin-up with
`SCRIMP_DAE_RANK_EPS_SHIFT=auto` and
the **default** `SCRIMP_DAE_RANK_RELATIVE_CUTOFF=1e-10`.
Run it first as a *fresh short* `T=.08 s` pilot;
keep all original PETSc/GetFEM model and BDF2 settings,
run the existing `swe_moving_tank_tests.py --check-output`
and `swe_moving_tank_media.py`, and inspect the
actual EPS shift/positive gap/nulldefect/KKT and original
DAE accuracy. Do not claim final integration without those
native gates. Generic automatic-rank/shift robustification
and production integration to `master` remain deferred.

## 9 Dec 2026 — auto EPS selected-shift native parity at fixed rank cutoff

The user executed **all 7** source-only auto-shift tests plus **19**
previous generic rank tests successfully, followed by the **real**
`nu=0.02`, 258-DOF moving-tank spin-up under
`SCRIMP_DAE_RANK_SPECTRAL_ENGINE=eps`,
`SCRIMP_DAE_RANK_EPS_SHIFT=auto`, and the separately
qualified **fixed** relative rank cutoff `2e-11`.

Original native PETSc/SLEPc/GetFEM run:
```text
ISSUE43_EPS_AUTO_SHIFT selected=3.20397302e-07
 threshold=2.00248314e-08 attempted=[3.203973018164651e-07]
 gap=1.77139163e-06
ISSUE43_EPS_POLISH nullity=2 mode=bordered_mumps
 pre_null_max_defect=2.35611736e-12
 post_null_max_defect=3.03660835e-18
 bordered_max_defect=2.26026802e-16
ISSUE43_EPS_SPECTRAL Jaa_size=172 nullity=2
 gap=1.77139163e-06 shift=3.20397302e-07
ISSUE43_EPS_REDUCED_KKT size=88 residual=7.58601788e-27
Algebraic DAE initial projection true ||F_a||=1.21557306e-12
 accuracy goal=1e-11 accuracy_met=True
Steps: 44 (0 rejected, 0 Nonlinear solver failures)
UNIFIED STATUS: PASS_NATIVE_SOLVE_WITH_DIAGNOSTICS
SPINUP EVIDENCE integrity=PASS_SPINUP_EVIDENCE_INTEGRITY
 equilibrium=NOT_YET_NEAR_STEADY_PARABOLA
PASS_SAVED_NATIVE_SOLUTIONS ... cases=1
```

**Independent archive comparison:** the full user-uploaded
`spinup_smoke_20261209_211811.zip` (MANUAL `shift=4e-7`)
and `spinup_auto_eps_20261209_212512.zip` (AUTO
`shift=3.203973018164651e-7`) were opened and all
*45 genuine accepted PETSc states* compared. Both ZIPs have
`native_states.npz z.shape=(45,258)`. The time grids
are **exactly equal**, maximum absolute FE-coefficient
difference is `3.3068166260807885e-17`, maximum
`omega(t)` difference `4.336808689942018e-19 rad/s`,
and maximum sampled-depth, mass, and total-energy
differences are **zero**. Same physical
`parameters.json`, `run_configuration.json`, and
the SAME simulation source SHA-256
`993697d746ef076d82034b9d87a392ba24f2807588bcca5c8c0f7747c648bd21`.
The actual auto output `report.json` contains
`hermitian_eps_shift_selection` under
`native.initializer.rank_reduced_distributed`, with
`mode=auto`, `search_trials=1`, the unchanged rank threshold,
and the exact attempted-shift list.

This certifies **short-time native trajectory parity of
automatic and manual shift selection at fixed cutoff**.
It does NOT yet demonstrate automatic retry/gap adaptation
under the default rank cutoff `1e-10`, native MPI2/4
qualification, full steady centrifugal parabola, or
generic production readiness.

The user's final stand-alone Python comparison initially raised
`KeyError: 'OUT'` ONLY because the shell variable `OUT`
was not exported to Python's `os.environ`; this was
not an SCRIMP, PETSc, or physics error. The independent
archive-based comparison above resolves that evidence gap.

**Next scoped experiment:** repeat same `T=.08 s`,
`nu=.02` physical pilot with
`unset SCRIMP_DAE_RANK_RELATIVE_CUTOFF` (default
`1e-10`) and `SCRIMP_DAE_RANK_EPS_SHIFT=auto`,
in a FRESH output directory; require an actual reported
automatic retry (`attempted` contains >1 shift),
strict same native KKT/DAE and physics gates, and
whole-state parity to the two already-qualified archives.
If the search fails closed, preserve its full Ritz/gap
diagnostic and refine only GENERIC algorithmic selection
under source-isolated tests; never silently alter rank
cutoff, pin model-specific shift, or weaken DAE checks.
All research remains isolated from `master` and releases.
