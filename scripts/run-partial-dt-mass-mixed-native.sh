#!/usr/bin/env bash
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
image="${SCRIMP_PARTIAL_MASS_IMAGE:-ghcr.io/g-haine/scrimp:1.3.0}"
mkdir -p sandbox/outputs
out="$(mktemp -d "$root/sandbox/outputs/partial-mass-mixed-$(git rev-parse --short HEAD)-XXXXXXXX")"
printf 'source_revision=%s\nimage=%s\nmode=two_selective_bricks\n' \
   "$(git rev-parse HEAD)" "$image" > "$out/manifest.txt"
for ranks in 1 2; do
  mkdir -p "$out/work_${ranks}"
  container_out="/work/${out#"$root"/}"
  echo "True nonlinear GetFEM/PETSc two-projector assembly, MPI=$ranks"
  docker run --rm --user "$(id -u):$(id -g)" \
    -e HOME=/tmp -e XDG_CACHE_HOME=/tmp/.cache -e PYTHONPATH=/work \
    -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
    -e SCRIMP_PARTIAL_MASS_MIXED=1 \
    -v "$root:/work:rw" -w "${container_out}/work_${ranks}" \
    "$image" mpiexec --oversubscribe --bind-to none -n "$ranks" \
      python -u /work/sandbox/probe_partial_dt_mass_native.py \
    2>&1 | tee "$out/mpi${ranks}.log"
  grep -q '"mass_configuration": "two_selective_bricks"' "$out/mpi${ranks}.log"
  grep -q '"status": "PASS_PARTIAL_NONLINEAR_DT_NATIVE"' "$out/mpi${ranks}.log"
done
printf 'PASS_PARTIAL_DT_MASS_TWO_SELECTIVE_BRICKS_MPI1_MPI2\n' \
  | tee "$out/summary.txt"
echo "Native mixed mass evidence: $out"
