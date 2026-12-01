#!/usr/bin/env bash
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
image="${SCRIMP_PARTIAL_MASS_IMAGE:-ghcr.io/g-haine/scrimp:1.3.0}"
command -v docker >/dev/null || {
  echo "Docker is required for native GetFEM/PETSc checks" >&2
  exit 2
}

revision="$(git rev-parse HEAD)"
out="$root/sandbox/outputs/partial-mass-$(git rev-parse --short HEAD)-$(date -u +%Y%m%dT%H%M%SZ)-$$"
mkdir -p "$out"
printf 'source_revision=%s\nimage=%s\n' "$revision" "$image" > "$out/manifest.txt"

# The released numerical image provides the dependencies; PYTHONPATH
# explicitly uses the checkout's UNRELEASED source tree.
run=(
  docker run --rm
  --user "$(id -u):$(id -g)"
  --env HOME=/tmp
  --env XDG_CACHE_HOME=/tmp/.cache
  --env PYTHONPATH=/work
  --volume "$root:/work:rw"
  --workdir /work
  "$image"
)

"${run[@]}" python -c '
import pathlib, scrimp
path = pathlib.Path(scrimp.__file__).resolve()
print("SCRIMP experimental source:", path)
assert str(path).startswith("/work/scrimp/"), (
  "Unexpected stable-image SCRIMP import: " + str(path)
)
' 2>&1 | tee "$out/import.log"

"${run[@]}" python tests/test_partial_dt_mass.py 2>&1 | tee "$out/host-unit.log"

for ranks in 1 2; do
  echo "=== Native GetFEM/PETSc partial-mass test: MPI=$ranks ==="
  if [[ "$ranks" == 1 ]]; then
    "${run[@]}" python -u sandbox/probe_partial_dt_mass_native.py \
      2>&1 | tee "$out/mpi1.log"
  else
    "${run[@]}" mpiexec -n 2 python -u sandbox/probe_partial_dt_mass_native.py \
      2>&1 | tee "$out/mpi2.log"
  fi
  grep -q '"status": "PASS_PARTIAL_NONLINEAR_DT_NATIVE"' \
    "$out/mpi${ranks}.log"
done
printf 'PASS_PARTIAL_DT_MASS_NATIVE_MPI1_MPI2\n' | tee "$out/summary.txt"
echo "Complete source-native evidence: $out"
