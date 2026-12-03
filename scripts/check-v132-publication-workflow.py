#!/usr/bin/env python3
"""Static guard: v1.3.2 is manually published only after accepted gates."""
from pathlib import Path
import re
import subprocess
import yaml

root = Path(__file__).resolve().parents[1]
file = root / ".github/workflows/v132-publish.yml"
source = file.read_text(encoding="utf-8")
spec = yaml.safe_load(source)
assert isinstance(spec, dict) and "jobs" in spec
trigger = spec.get("on", spec.get(True))
assert isinstance(trigger, dict), trigger
assert set(trigger) == {"workflow_dispatch"}, trigger
assert spec["env"]["TAG"] == "v1.3.2"
assert spec["env"]["IMAGE"] == "ghcr.io/g-haine/scrimp:1.3.2"
assert spec["env"]["BASE"].endswith(
    "@sha256:8c73b8c1b2d2a56c5f211546e4849080ce1bd2fbd77056ca80b6b0dfea6c9dd8"
)
jobs = spec["jobs"]
assert set(jobs) == {"qualify-and-draft", "fresh-verify-and-publish"}
qualification = jobs["qualify-and-draft"]
verification = jobs["fresh-verify-and-publish"]
assert qualification["if"] == "github.ref == 'refs/heads/master'"
assert verification["if"] == "github.ref == 'refs/heads/master'"
assert verification["needs"] == "qualify-and-draft"
assert qualification["permissions"]["packages"] == "write"
assert qualification["permissions"]["contents"] == "write"
assert verification["permissions"]["packages"] == "read"
assert verification["permissions"]["contents"] == "write"
assert "FROM scratch AS release" in (
    root / "docker/Dockerfile.v132-release"
).read_text()

for job_name, job in jobs.items():
    scripts = [step["run"] for step in job["steps"] if "run" in step]
    assert len(scripts) >= 3, job_name
    for script in scripts:
        assert not re.search(r"^\s*set\s+\+e\b", script, re.MULTILINE)
        bash = re.sub(r"\$\{\{[^}]+\}\}", "STATIC_TEST_VALUE", script)
        run = subprocess.run(["bash", "-n"], input=bash,
                             text=True, capture_output=True)
        assert run.returncode == 0, (job_name, run.stderr, bash[:500])

qualify_start = source.index("  qualify-and-draft:")
verify_start = source.index("  fresh-verify-and-publish:")
assert qualify_start < verify_start
assert source.index("docker build --pull=false") < source.index('docker push "$IMAGE"')
assert source.index("docker run --rm --network none") < source.index('docker push "$IMAGE"')
assert source.index('docker push "$IMAGE"') < source.index('gh release create "$TAG"')
assert source.index('gh release create "$TAG"') < verify_start
assert source.index('gh release edit "$TAG" --draft=false') > verify_start
assert "gh issue close" not in source
print("PASS_V132_MANUAL_PUBLICATION_SOURCE_AND_BASH_GATES")
