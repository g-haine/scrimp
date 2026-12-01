#!/usr/bin/env bash
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
image="${SCRIMP_PARTIAL_MASS_IMAGE:-ghcr.io/g-haine/scrimp:1.3.0}"
revision="$(git rev-parse HEAD)"
mkdir -p sandbox/outputs
out="$(mktemp -d "$root/sandbox/outputs/partial-mass-refine-${revision:0:8}-XXXXXXXX")"
printf 'source_revision=%s\nimage=%s\nt_final=0.0003\n' "$revision" "$image" > "$out/manifest.txt"

base=(
  docker run --rm
  --user "$(id -u):$(id -g)"
  --env HOME=/tmp
  --env XDG_CACHE_HOME=/tmp/.cache
  --env MPLBACKEND=Agg
  --env PYTHONPATH=/work
  --env PYTHONNOUSERSITE=1
  --env OMP_NUM_THREADS=1
  --env OPENBLAS_NUM_THREADS=1
  --env SCRIMP_GETFEM_MATRIX_MODE=distributed
  --env SCRIMP_GETFEM_BRIDGE_DISTRIBUTED=coo
  --env SCRIMP_MATRIX_MEMORY_MODE=compact
  --env SCRIMP_MUMPS_RESET_POLICY=on_change
  --env SCRIMP_GETFEM_RHS_MODE=auto
  --env SCRIMP_NONLINEAR_RESIDUAL_FORM=direct_getfem
  --volume "$root:/work:ro"
  --volume "$out:/artifacts:rw"
)

for spec in "coarse:0.0001" "medium:0.00005" "fine:0.000025"; do
  name="${spec%%:*}"
  dt="${spec##*:}"
  mkdir -p "$out/work_${name}" "$out/${name}"
  echo "True nonlinear partial-mass SWE BDF2: dt=$dt, t_final=0.0003, MPI=1"
  if ! "${base[@]}" --workdir "/artifacts/work_${name}" "$image" \
      timeout -k 5s 240s \
      mpiexec --oversubscribe --bind-to none -n 1 \
      python -u /work/sandbox/probe_v130_issue28_shallow_short_physical.py \
        --out "/artifacts/${name}" --dt "$dt" --final-time 0.0003 \
        --capture-full-fe \
      > "$out/${name}.log" 2>&1; then
    echo "FAIL true physical corrected SWE BDF2 dt=$dt" >&2
    tail -n 150 "$out/${name}.log" >&2
    echo "All native evidence retained: $out" >&2
    exit 1
  fi
  grep -a 'ISSUE28 SHALLOW SHORT PHYSICAL' "$out/${name}.log"
done

"${base[@]}" --workdir /artifacts "$image" \
  python -u /work/sandbox/compare_partial_dt_shallow_refinement.py /artifacts \
  2>&1 | tee "$out/compare.log"

grep -q '"status": "AUDITED_PARTIAL_DT_SWE_BDF2_THREE_GRID"' "$out/compare.log"
echo "COMPLETE_PARTIAL_DT_SWE_BDF2_REFINEMENT_AUDIT" | tee "$out/summary.txt"
echo "Native evidence: $out"
