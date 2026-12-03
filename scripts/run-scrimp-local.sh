#!/usr/bin/env bash
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
#
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

# One reusable locally compiled SCRIMP image; all simulations remain in
# this Git repository's sandbox/ and outputs/. Do not make a per-PDE
# Dev Container, separate Python project or extra worktree.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
IMAGE="${SCRIMP_LOCAL_IMAGE:-scrimp-mpi:research}"
HOST_DIR="${SCRIMP_SIM_DIR:-$ROOT}"
MPI_RANKS="${SCRIMP_MPI_RANKS:-1}"

if [[ "$#" -lt 1 ]]; then
    echo "Usage: bash scripts/run-scrimp-local.sh sandbox/model.py [arguments]" >&2
    echo "Environment: SCRIMP_LOCAL_IMAGE=$IMAGE SCRIMP_MPI_RANKS=$MPI_RANKS" >&2
    exit 2
fi
if [[ ! -d "$HOST_DIR" ]]; then
    echo "ERROR: simulation workdir does not exist: $HOST_DIR" >&2
    exit 2
fi
HOST_DIR="$(cd "$HOST_DIR" && pwd -P)"
if ! [[ "$MPI_RANKS" =~ ^[0-9]+$ ]] || (( MPI_RANKS < 1 )); then
    echo "ERROR: SCRIMP_MPI_RANKS must be a positive integer" >&2
    exit 2
fi
if [[ "${SCRIMP_DOCKER_NO_SUDO:-1}" == "1" ]]; then
    DOCKER=(docker)
else
    DOCKER=(sudo docker)
fi
if ! "${DOCKER[@]}" image inspect "$IMAGE" >/dev/null 2>&1; then
    echo "ERROR: local image '$IMAGE' is absent." >&2
    echo "Build it first: bash scripts/build-scrimp-local.sh" >&2
    exit 2
fi

# Refuse to launch the old research image after updating the Git checkout.
IMAGE_VERSION="$("${DOCKER[@]}" image inspect --format \
    '{{ index .Config.Labels "org.opencontainers.image.version" }}' "$IMAGE")"
if [[ "$IMAGE_VERSION" != "1.3.2" ]]; then
    echo "ERROR: image $IMAGE is version ${IMAGE_VERSION}, expected 1.3.2." >&2
    echo "Rebuild locally: bash scripts/build-scrimp-local.sh" >&2
    exit 2
fi

# Use the host identity to keep output files writable outside Docker.
# Use the Conda environment's absolute binary paths to avoid requiring
# micromamba shell activation for the arbitrary user's uid.
PYTHON=/opt/conda/envs/scrimp/bin/python
MPIEXEC=/opt/conda/envs/scrimp/bin/mpiexec
ARGS=(
    run --rm
    --user "$(id -u):$(id -g)"
    --env HOME=/tmp
    --env XDG_CACHE_HOME=/tmp/.cache
    --env MPLBACKEND=Agg
    --env OMP_NUM_THREADS=1
    --env OPENBLAS_NUM_THREADS=1
    --volume "$HOST_DIR:/work:rw"
    --workdir /work
)
echo "SCRIMP local image: $IMAGE"
echo "Shared simulation workspace: $HOST_DIR"
echo "Host-persistent outputs: $HOST_DIR/outputs"
if (( MPI_RANKS == 1 )); then
    exec "${DOCKER[@]}" "${ARGS[@]}" --entrypoint "$PYTHON" "$IMAGE" "$@"
fi
EXTRA_MPI=()
if [[ "${SCRIMP_MPI_OVERSUBSCRIBE:-0}" == "1" ]]; then
    EXTRA_MPI=(--oversubscribe)
fi
exec "${DOCKER[@]}" "${ARGS[@]}" --entrypoint "$MPIEXEC" "$IMAGE" \
    "${EXTRA_MPI[@]}" -n "$MPI_RANKS" "$PYTHON" "$@"
