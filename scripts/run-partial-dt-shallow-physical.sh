#!/usr/bin/env bash
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
image="${SCRIMP_PARTIAL_MASS_IMAGE:-ghcr.io/g-haine/scrimp:1.3.0}"
command -v docker >/dev/null || {
  echo "Docker required for physical GetFEM/PETSc regression" >&2
  exit 2
}

revision="$(git rev-parse HEAD)"
mkdir -p sandbox/outputs
out="$(mktemp -d "$root/sandbox/outputs/partial-mass-physical-${revision:0:8}-XXXXXXXX")"
printf 'source_revision=%s\nimage=%s\nmodel=original_shallow_water_with_partial_dt_mass\ndt=0.0001\nt_final=0.0003\n' \
  "$revision" "$image" > "$out/manifest.txt"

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

for ranks in 1 2; do
  mkdir -p "$out/work_${ranks}" "$out/result_${ranks}"
  echo "Physical corrected SWE BDF2: MPI=$ranks, 3 accepted steps expected"
  if ! "${base[@]}" --workdir "/artifacts/work_${ranks}" "$image" \
      timeout -k 5s 240s \
      mpiexec --oversubscribe --bind-to none -n "$ranks" \
      python -u /work/sandbox/probe_v130_issue28_shallow_short_physical.py \
        --out "/artifacts/result_${ranks}" \
        --dt 0.0001 --final-time 0.0003 --capture-full-fe \
      > "$out/mpi_${ranks}.log" 2>&1; then
    echo "FAIL true physical corrected SWE BDF2 MPI=$ranks" >&2
    tail -n 150 "$out/mpi_${ranks}.log" >&2
    echo "All evidence retained: $out" >&2
    exit 1
  fi
  grep -a 'ISSUE28 SHALLOW SHORT PHYSICAL' "$out/mpi_${ranks}.log"
done

echo "Comparing actual full FE trajectories and physical integrals MPI1/2"
"${base[@]}" --workdir /artifacts "$image" \
    python -u /work/sandbox/compare_partial_dt_shallow_physical.py /artifacts \
    2>&1 | tee "$out/compare.log"
grep -q '"status": "PASS_PARTIAL_DT_PHYSICAL_BDF2_MPI1_MPI2"' "$out/compare.log"
echo "PASS_PARTIAL_DT_PHYSICAL_BDF2_MPI1_MPI2" | tee "$out/summary.txt"
echo "Native physical evidence: $out"
