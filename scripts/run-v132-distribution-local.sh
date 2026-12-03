#!/usr/bin/env bash
# Local, fail-closed production-image qualification. NEVER pushes images.
# Run only after 'docker pull ghcr.io/g-haine/scrimp:1.3.1'.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
IMAGE="scrimp-mpi:v1.3.2-rc1"
BASE="ghcr.io/g-haine/scrimp:1.3.1@sha256:8c73b8c1b2d2a56c5f211546e4849080ce1bd2fbd77056ca80b6b0dfea6c9dd8"
REVISION="$(git rev-parse HEAD)"

test -z "$(git status --porcelain --untracked-files=no)" || {
    echo "ERROR: commit tracked changes before building" >&2
    exit 2
}
docker image inspect "$BASE" >/dev/null || {
    echo "ERROR: base is not local. Run: docker pull ghcr.io/g-haine/scrimp:1.3.1" >&2
    exit 2
}
docker buildx version >/dev/null
STAGE="$(mktemp -d -t scrimp-v132-distribution.XXXXXXXX)"
trap 'rm -rf -- "$STAGE"' EXIT
mkdir "$STAGE/context" "$STAGE/project"
python scripts/audit-v130-docker-context.py --stage-to "$STAGE/context"
for name in sloshing_tank.py tank_convergence.py README_lumped_tank.md; do
    test ! -e "$STAGE/context/sandbox/$name"
done

docker buildx build --load --pull=false --network=none --progress=plain \
    --file "$STAGE/context/docker/Dockerfile.v132-release" \
    --build-arg "SCRIMP_NATIVE_BASE=$BASE" \
    --build-arg "SCRIMP_REVISION=$REVISION" \
    --tag "$IMAGE" "$STAGE/context"

test "$(docker image inspect --format '{{index .Config.Labels "org.opencontainers.image.revision"}}' "$IMAGE")" = "$REVISION"
test "$(docker image inspect --format '{{index .Config.Labels "org.opencontainers.image.version"}}' "$IMAGE")" = "1.3.2"
docker run --rm --network none "$IMAGE" \
    mpiexec --oversubscribe --bind-to none -n 2 \
    python sandbox/smoke_modern_stack.py

python scripts/package-scrimp-project-template.py \
    --output "$STAGE/project.zip" \
    --image ghcr.io/g-haine/scrimp:1.3.2
python - "$STAGE/project.zip" "$STAGE/project" <<'PY'
from pathlib import Path
from zipfile import ZipFile
import json
import sys
archive, target = sys.argv[1:]
with ZipFile(archive) as z:
    assert z.testzip() is None
    assert all(not n.startswith("/") and ".." not in Path(n).parts
               for n in z.namelist())
    config = json.loads(
        z.read("scrimp-project/.devcontainer/devcontainer.json"))
    assert config["image"] == "ghcr.io/g-haine/scrimp:1.3.2"
    z.extractall(target)
PY
PROJECT="$STAGE/project/scrimp-project"
docker run --rm --network none --user "$(id -u):$(id -g)" \
    -e HOME=/tmp -e XDG_CACHE_HOME=/tmp/.cache \
    -v "$PROJECT:/work:rw" -w /work "$IMAGE" \
    python simulations/first_simulation.py
test -s "$PROJECT/outputs/oscillator.csv"
docker run --rm --network none --user "$(id -u):$(id -g)" \
    -e HOME=/tmp -e XDG_CACHE_HOME=/tmp/.cache \
    -v "$PROJECT:/work:rw" -w /work "$IMAGE" \
    mpiexec --oversubscribe --bind-to none -n 2 \
    python simulations/mpi_check.py

echo "PASS_V132_CLEAN_FLATTENED_OCI_NATIVE_MPI_AND_USER_PROJECT $REVISION"
echo "NOTE: This local image is not the published GHCR image."
