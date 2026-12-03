#!/usr/bin/env bash
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
#
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

# Compile the SCRIMP numerical runtime on THIS workstation from the
# CURRENT local checkout. Do not fetch a prebuilt SCRIMP image from GHCR.
#
# GetFEM (with reviewed patches) and PETSc Python bindings are compiled in
# Docker, while native PETSc/SLEPc/MUMPS packages are resolved by micromamba.
# A clean, temporary source context prevents gigabytes of simulation data
# from entering Docker; heavy native build layers reuse BuildKit caches.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
IMAGE="${SCRIMP_LOCAL_IMAGE:-scrimp-mpi:research}"
MAKE_JOBS="${MAKE_JOBS:-4}"

# Deliberately keep ONE stable local tag across subsequent rebuilds.
# Never clobber the historical scrimp-mpi:local or published GHCR tags.
if [[ -z "$IMAGE" || "$IMAGE" == "scrimp-mpi:local" || "$IMAGE" == *:latest ]]; then
    echo "ERROR: choose a dedicated stable local tag (default scrimp-mpi:research)." >&2
    exit 2
fi
if [[ "${SCRIMP_DOCKER_NO_SUDO:-1}" == "1" ]]; then
    DOCKER=(docker)
else
    DOCKER=(sudo docker)
fi
if ! "${DOCKER[@]}" buildx version >/dev/null 2>&1; then
    echo "ERROR: Docker Buildx is missing or inaccessible: ${DOCKER[*]} buildx version" >&2
    exit 2
fi

cd "$ROOT"
# A Git worktree is the unit of ownership: no second project checkout.
if [[ "$(git rev-parse --show-toplevel)" != "$ROOT" ]]; then
    echo "ERROR: this script must run from a SCRIMP Git worktree." >&2
    exit 2
fi

# Require the published numerical code version, while still compiling
# ALL native GetFEM/PETSc dependencies locally and reusing BuildKit caches.
if ! grep -Eq '^[[:space:]]*version[[:space:]]*=[[:space:]]*"1[.]3[.]2"' setup.py; then
    echo "ERROR: expected SCRIMP 1.3.2 source; sync research/sloshing-tank first." >&2
    exit 2
fi
REV="$(git rev-parse HEAD)"
# The audit stages tracked files from the actual working tree. Make any
# uncommitted library changes explicit rather than claiming exact Git
# reproducibility; they can be used deliberately for research.
if [[ -n "$(git status --porcelain --untracked-files=no)" ]]; then
    echo "WARNING: modified tracked sources will be included in this local image." >&2
    echo "         Image provenance will say ${REV}-dirty." >&2
    REV="${REV}-dirty"
fi

STAGE="$(mktemp -d -t scrimp-local-context.XXXXXXXX)"
trap 'rm -rf -- "$STAGE"' EXIT
echo "Auditing a temporary source-only Docker context..."
python3 scripts/audit-v130-docker-context.py --stage-to "$STAGE"

echo "Compiling LOCAL image: $IMAGE"
echo "Local source: $ROOT"
echo "Source revision: $REV"
echo "Native build parallelism: MAKE_JOBS=$MAKE_JOBS"
echo "BuildKit reuses cached native packages and GetFEM compilation."
"${DOCKER[@]}" buildx build --load --progress=plain \
    --file "$STAGE/docker/Dockerfile" \
    --tag "$IMAGE" \
    --build-arg "SCRIMP_REVISION=$REV" \
    --build-arg "MAKE_JOBS=$MAKE_JOBS" \
    "$STAGE"

"${DOCKER[@]}" image inspect --format \
    'LOCAL SCRIMP image ID={{.Id}} source={{index .Config.Labels "org.opencontainers.image.revision"}}' \
    "$IMAGE"
echo "PASS_LOCAL_SCRIMP_IMAGE_BUILD"
echo "Next: bash scripts/run-scrimp-local.sh sandbox/sloshing_tank.py --self-test"
