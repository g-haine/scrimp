#!/usr/bin/env bash
# SCRIMP v1.3.2 LOCAL acceptance. Absolutely no push, tag or GitHub Actions.
# Run INSIDE the already-existing Ubuntu Dev Container with GetFEM/PETSc/MPI.
set -euo pipefail

usage() {
  echo "Usage: bash scripts/run-v132-local-qualification.sh --quick|--all" >&2
  exit 2
}
[[ $# == 1 ]] || usage
case "$1" in --quick|--all) scope="$1" ;; *) usage ;; esac
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
branch="$(git branch --show-current)"
[[ "$branch" == release/1.3.2-preparation ]] || {
  echo "Refusing to qualify unexpected branch: $branch" >&2; exit 2;
}
[[ "$(python -c 'from importlib.metadata import version;print(version("scrimp"))')" == "1.3.2" ]] || {
  echo "Python environment does not report SCRIMP 1.3.2. Run:" >&2
  echo "  python -m pip install --no-deps -e ." >&2
  exit 2
}
export PYTHONPATH="$root${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export SCRIMP_NONLINEAR_RESIDUAL_FORM=direct_getfem
export SCRIMP_MUMPS_RESET_POLICY=on_change
# Default auto is INTENTIONALLY NOT set here: test the actual release default.
unset SCRIMP_NONLINEAR_MASS_WEAK
# No test data or artifacts overwrite any previous user's simulations.
mkdir -p "$root/sandbox/outputs"
evidence="$(mktemp -d "$root/sandbox/outputs/v132-local-${scope#--}-$(date +%Y%m%d)-XXXXXXXX")"
printf 'Scope: %s\nEvidence: %s\nSource: %s\n' \
  "$scope" "$evidence" "$(git rev-parse HEAD)" | tee "$evidence/run-info.txt"

python - "$evidence" <<'PY'
import json,sys,subprocess,pathlib
root=pathlib.Path(sys.argv[1]);
metadata={"scope":"v132-local-qualification","source":subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
 "branch":subprocess.check_output(["git","branch","--show-current"],text=True).strip(),
 "published_sources_immutable":True,"github_actions_invoked":False}
(root/"source.json").write_text(json.dumps(metadata,indent=2)+"\n")
PY

failures=0
cases=0
timeout_case="${SCRIMP_V132_CASE_TIMEOUT:-900s}"
run_case() {
  local label="$1" workdir="$2" ranks="$3"; shift 3
  local dest="$evidence/runs/$label"
  mkdir -p "$dest"
  local rc=0
  echo "RUN $label (MPI=$ranks) : $*"
  (
    cd "$workdir"
    timeout -k 15s "$timeout_case" \
      mpiexec --oversubscribe --bind-to none -n "$ranks" \
      python -u "$@"
  ) >"$dest/run.log" 2>&1 || rc=$?
  printf '%s\t%s\t%s\n' "$label" "$ranks" "$rc" >>"$evidence/results.tsv"
  echo "$rc" >"$dest/exitcode.txt"
  cases=$((cases+1))
  if [[ "$rc" != 0 ]]; then
    failures=$((failures+1))
    echo "FAIL $label (exit $rc); last 35 lines:" >&2
    tail -n 35 "$dest/run.log" >&2 || true
  else
    echo "PASS $label"
  fi
}

# Fundamental source and default-path gates; failures still leave logs.
run_source_gate() {
  local label="$1"; shift
  local dest="$evidence/runs/$label"
  mkdir -p "$dest"
  local rc=0
  timeout -k 15s "$timeout_case" "$@" >"$dest/run.log" 2>&1 || rc=$?
  printf '%s\t%s\t%s\n' "$label" "source" "$rc" >>"$evidence/results.tsv"
  echo "$rc" >"$dest/exitcode.txt"
  cases=$((cases+1))
  if [[ "$rc" != 0 ]]; then
    failures=$((failures+1))
    echo "FAIL $label:" >&2
    tail -n 45 "$dest/run.log" >&2 || true
  else echo "PASS $label"; fi
}

run_source_gate py_compile python -m compileall -q scrimp tests examples sandbox
run_source_gate release_defaults python -m unittest -v tests.test_v132_release_defaults
run_source_gate generic_unit python -m unittest -v \
  tests.test_dae_index_reduced_core \
  tests.test_partial_dt_mass \
  tests.test_weak_mass_expression \
  tests.test_v130_shallow_mass_jacobian \
  tests.test_parallel_powers
run_source_gate published_immutable python scripts/check-v130-published-immutable.py
run_source_gate source_isolation python - <<'PY'
from pathlib import Path
import subprocess

research = {
    "sandbox/sloshing_tank.py",
    "sandbox/tank_convergence.py",
    "sandbox/README_lumped_tank.md",
}

changes = subprocess.check_output(
    [
        "git", "diff", "--name-status",
        "10a68acd56a29c22a1be79323850de03d14af525",
    ],
    text=True,
).splitlines()

assert changes, "Empty release candidate"

deleted = set()

for line in changes:
    fields = line.split("\t")
    assert len(fields) == 2, line
    status, path = fields

    if path in research:
        assert status == "D", line
        deleted.add(path)
        continue

    if path == ".github/workflows/v131-publish.yml":
        assert status == "M", line
        # The release_defaults gate verifies the exact
        # workflow modification against the historical source.
        continue

    if path == ".github/workflows/v132-publish.yml":
        assert status == "A", line
        # The release_defaults gate verifies manual dispatch only.
        continue

    lower = path.lower()

    assert "sloshing" not in lower, path
    assert "tank_convergence" not in lower, path
    assert not path.startswith("examples/published/"), path
    assert not path.startswith(".github/workflows/"), path

assert deleted == research, (deleted, research)
assert all(not Path(path).exists() for path in research)

print(
    "PASS_V132_NO_SLOSHING_AND_PUBLISHED_IMMUTABLE",
    len(changes),
    "changed paths;",
    len(deleted),
    "research files excluded",
)
PY

# True DAE initialization on two CANONICAL independent models.
run_case dae_mass_spring_dense "$root" 1 tests/test_dae_algebraic_other_models.py \
  --model mass_spring --backend dense
run_case dae_mass_spring_sparse_mpi2 "$root" 2 tests/test_dae_algebraic_other_models.py \
  --model mass_spring --backend sparse
run_case dae_pendulum_dense "$root" 1 tests/test_dae_algebraic_other_models.py \
  --model pendulum --backend dense
run_case dae_pendulum_sparse_mpi2 "$root" 2 tests/test_dae_algebraic_other_models.py \
  --model pendulum --backend sparse

# Production GetFEM/PETSc residual/Jacobian parity: old vs weak path.
# The explicit 0 is the BASELINE, and the probe explicitly enables 1.
(
  export SCRIMP_PARTIAL_MASS_MIXED=1
  export SCRIMP_ISSUE39_OPT_IN_WEAK=1
  export SCRIMP_NONLINEAR_MASS_WEAK=0
  run_case mass_polynomial_mpi2 "$root" 2 sandbox/probe_partial_dt_mass_native.py
  SCRIMP_ISSUE39_LUMPED_MASS=1 run_case mass_global_mpi2 "$root" 2 \
    sandbox/probe_partial_dt_mass_native.py
)

if [[ "$scope" == --all ]]; then
  # Full pre-existing test discovery, not only the new feature unit tests.
  # The timeout prevents a hang from consuming the entire local run.
  run_source_gate full_unit_discovery python -m unittest discover \
    -s tests -p 'test_*.py'

  # MPI parity at 1/2/4 ranks; the research prototype never silently
  # changes differential initial conditions or falls back to pseudo.
  run_case dae_mass_spring_sparse_mpi4 "$root" 4 tests/test_dae_algebraic_other_models.py \
    --model mass_spring --backend sparse
  run_case dae_pendulum_sparse_mpi4 "$root" 4 tests/test_dae_algebraic_other_models.py \
    --model pendulum --backend sparse
  (
    export SCRIMP_NONLINEAR_MASS_WEAK=0
    export SCRIMP_PARTIAL_MASS_MIXED=1 SCRIMP_ISSUE39_OPT_IN_WEAK=1
    export SCRIMP_ISSUE39_MASS_CASE=rational
    run_case mass_rational_mpi2 "$root" 2 sandbox/probe_partial_dt_mass_native.py
  )
  run_case getfem_exact_weak_mpi2 "$root" 2 sandbox/probe_v131_exact_partial_mass_weak.py
  run_case production_callback_benchmark_mpi1 "$root" 1 sandbox/bench_issue39_callbacks.py \
    --mesh-size 0.1 --repetitions 25
  run_case production_callback_benchmark_mpi2 "$root" 2 sandbox/bench_issue39_callbacks.py \
    --mesh-size 0.1 --repetitions 25

  # Cover ALL 10 maintained top-level examples, not just the old nine
  # output cases. Every invocation has its own new work directory.
  run_example() {
    local label="$1" ranks="$2" module="$3"; shift 3
    local wd="$evidence/examples/$label"
    mkdir -p "$wd"
    run_case "$label" "$wd" "$ranks" -m "$module" "$@"
  }
  run_example mass_spring 1 examples.mass_spring_damper
  run_example nonlinear_pendulum 1 examples.nonlinear_pendulum
  run_example heat 1 examples.heat --final-time .06 --time-step .01
  run_example heat_wave 1 examples.heat_wave \
    --final-time .02 --time-step .002 --save-step .002
  run_example shallow_water 1 examples.shallow_water \
    --final-time .02 --time-step .0001 --save-step .002
  run_example wave_2d 1 examples.wave
  run_example wave_dissipative 1 examples.wave_dissipative
  run_example wave_coenergy 1 examples.wave_coenergy
  run_example wave_1d 1 examples.wave_1d --final-time .04 --time-step .004 \
    --output "$evidence/examples/wave_1d/physical" --export --check
  run_example maxwell_3d 1 examples.maxwell_3d \
    --mesh-size .7 --final-time .2 --time-step .02 \
    --output "$evidence/examples/maxwell_3d/physical" --check --export
  run_example wave_1d_mpi2 2 examples.wave_1d \
    --final-time .04 --time-step .004 \
    --output "$evidence/examples/wave_1d_mpi2/physical" --check
  run_example heat_wave_mpi2 2 examples.heat_wave \
    --final-time .02 --time-step .002 --save-step .002
  run_example maxwell_3d_mpi2 2 examples.maxwell_3d \
    --mesh-size .7 --final-time .2 --time-step .02 \
    --output "$evidence/examples/maxwell_3d_mpi2/physical" --check

  # Validate actual outputs as well as process return codes. This gate
  # catches no-op scripts that exit 0 without producing real native data.
  run_source_gate canonical_example_output_integrity python - "$evidence" <<'PY_CHECK'
import json,sys
from pathlib import Path
from xml.etree import ElementTree as ET
root=Path(sys.argv[1]); problems={
 'mass_spring':'mass_spring_damper',
 'nonlinear_pendulum':'nonlinear_pendulum_free',
 'heat':'heat','heat_wave':'heat_wave',
 'shallow_water':'shallow_water',
 'wave_2d':'wave_2d',
 'wave_dissipative':'wave_dissipative',
 'wave_coenergy':'wave_coenergy',
 'heat_wave_mpi2':'heat_wave',
}
for label,system in problems.items():
 wd=root/'examples'/label
 out=wd/'outputs'/system
 if not out.is_dir():raise RuntimeError(f'{label}: missing {out}')
 if sorted(p.name for p in (wd/'outputs').iterdir())!=[system]:
  raise RuntimeError(f'{label}: unexpected output directories')
 for ext in ('png','svg','npz'):
  files=list((out/ext).glob('*.'+ext))
  if not files or any(f.stat().st_size<100 for f in files):
   raise RuntimeError(f'{label}: missing/empty {ext} under {out}')
 for pvd in out.rglob('*.pvd'):
  series=ET.parse(pvd).getroot().findall('.//DataSet')
  if len(series)<2: raise RuntimeError(f'{label}: missing VTK time sequence')
  for item in series:
   vtu=pvd.parent/item.attrib['file']
   if not vtu.is_file():raise RuntimeError(f'{label}: missing {vtu}')
 print('PASS_CANONICAL_REAL_GETFEM_OUTPUTS',label)
for label in ('wave_1d','maxwell_3d','wave_1d_mpi2','maxwell_3d_mpi2'):
 out=root/'examples'/label/'physical'
 if not (out/'rank0.json').is_file():
  raise RuntimeError(f'{label}: missing rank0 metadata')
 if not (out/'rank0.npz').is_file():
  raise RuntimeError(f'{label}: missing native arrays')
 metadata=json.loads((out/'rank0.json').read_text())
 if not any(str(metadata.get(k,'')).startswith('PASS') for k in ('status',)) and label.startswith('maxwell'):
  raise RuntimeError(f'{label}: failed physics checks')
 print('PASS_CANONICAL_REAL_GETFEM_OUTPUTS',label)
PY_CHECK
fi

# Recompute the final counters from recorded exit codes.
# Some run_case invocations execute in subshells.
cases="$(awk 'END {print NR+0}' "$evidence/results.tsv")"
failures="$(awk -F '\t' '$3 != 0 {n++} END {print n+0}' "$evidence/results.tsv")"

python - "$evidence" "$cases" "$failures" <<'PY'
import json,sys
from pathlib import Path
root=Path(sys.argv[1]); cases=int(sys.argv[2]); failures=int(sys.argv[3])
lines=(root/"results.tsv").read_text().splitlines()
records=[]
for line in lines:
    label,ranks,code=line.split("\t")
    records.append({"case":label,"ranks":ranks,"returncode":int(code),
                    "log":str(Path("runs")/label/"run.log")})
report={"status":"PASS_V132_LOCAL" if failures==0 else "FAIL_V132_LOCAL",
        "cases":cases,"failed":failures,"results":records,
        "github_actions_used":False,
        "physical_claim":"bounded examples, not long-horizon convergence"}
(root/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
print("\n"+json.dumps({k:v for k,v in report.items() if k!="results"},indent=2))
PY
printf '\nFull logs and summary: %s\n' "$evidence"
if (( failures )); then exit 1; fi
