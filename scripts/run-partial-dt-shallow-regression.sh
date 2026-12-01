#!/usr/bin/env bash
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
image="${SCRIMP_PARTIAL_MASS_IMAGE:-ghcr.io/g-haine/scrimp:1.3.0}"
command -v docker >/dev/null || {
  echo "Docker required for native nonlinear shallow-water test" >&2
  exit 2
}

revision="$(git rev-parse HEAD)"
mkdir -p sandbox/outputs
out="$(mktemp -d "$root/sandbox/outputs/partial-mass-shallow-${revision:0:8}-XXXXXXXX")"
printf 'source_revision=%s\nimage=%s\n' "$revision" "$image" > "$out/manifest.txt"

base=(
  docker run --rm
  --user "$(id -u):$(id -g)"
  --env HOME=/tmp
  --env XDG_CACHE_HOME=/tmp/.cache
  --env PYTHONPATH=/work
  --env PYTHONNOUSERSITE=1
  --env OMP_NUM_THREADS=1
  --env OPENBLAS_NUM_THREADS=1
  --env SCRIMP_GETFEM_MATRIX_MODE=distributed
  --env SCRIMP_GETFEM_BRIDGE_DISTRIBUTED=coo
  --env SCRIMP_MATRIX_MEMORY_MODE=compact
  --env SCRIMP_NONLINEAR_RESIDUAL_FORM=direct_getfem
  --volume "$root:/work:ro"
  --volume "$out:/artifacts:rw"
)

# This runs the actual canonical shallow-water weak forms with a nonzero
# perturbed state and derivative; no actual time steps are integrated.
# Legacy is an intentional negative control on the same nonlinear mass.
for ranks in 1 2; do
  for mode in default legacy; do
    mkdir -p "$out/work_${mode}_${ranks}"
    args=()
    if [[ "$mode" == legacy ]]; then
      args=(--env SCRIMP_NONLINEAR_MASS_JACOBIAN=legacy)
    fi
    echo "RUN corrected physical M_p[h], MPI=$ranks, Jacobian=$mode"
    "${base[@]}" "${args[@]}" \
      --workdir "/artifacts/work_${mode}_${ranks}" \
      "$image" \
      mpiexec --oversubscribe --bind-to none -n "$ranks" \
      python -u /work/sandbox/check_v130_shallow_water_mass_jacobian.py \
        --mesh 0.2 --epsilon 1e-6 --state-perturb 0.01 \
        --mode "$mode" --output-dir /artifacts \
      2>&1 | tee "$out/${mode}_${ranks}r.log"
  done
done

"${base[@]}" --workdir /artifacts "$image" \
  python -u /work/sandbox/compare_v130_shallow_water_mass_jacobian.py \
    /artifacts 2>&1 | tee "$out/compare.log"

test -f "$out/shallow_mass_jacobian_qualification.json"
echo "PASS_PARTIAL_DT_SHALLOW_FULL_RESIDUAL_MPI1_MPI2" | tee "$out/summary.txt"
echo "Native evidence: $out"
