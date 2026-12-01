#!/usr/bin/env python3
# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""Source-only checks for the v1.3.1 release publication pipeline.

Catch YAML/shell syntax errors before merging a workflow that may
publish immutable artifacts. This cannot test registry permissions.
"""
from pathlib import Path
import re
import subprocess
import sys
import yaml

root = Path(__file__).resolve().parents[1]
file = root / ".github/workflows/v131-publish.yml"
source = file.read_text(encoding="utf-8")
spec = yaml.safe_load(source)
assert isinstance(spec, dict) and "jobs" in spec
assert "qualify-and-draft" in spec["jobs"]
assert "fresh-verify-and-publish" in spec["jobs"]
qualified = spec["jobs"]["qualify-and-draft"]
verified = spec["jobs"]["fresh-verify-and-publish"]
assert qualified["permissions"]["contents"] == "write"
assert qualified["permissions"]["packages"] == "write"
assert verified["permissions"]["issues"] == "write"
assert verified["needs"] == "qualify-and-draft"
assert spec["env"]["IMAGE"] == "ghcr.io/g-haine/scrimp:1.3.1"
assert spec["env"]["TAG"] == "v1.3.1"
assert "numpy>=1.24,<3" in source, "host NumPy is required by partial mass source tests"
# With PyYAML YAML 1.1 the key 'on' may parse as Boolean True.
trigger = spec.get("on", spec.get(True))
assert "push" in trigger and trigger["push"]["branches"] == ["master"]
assert "workflow_dispatch" in trigger
assert "setup.py" in trigger["push"]["paths"]
for job_name, job in spec["jobs"].items():
    run_steps = [step["run"] for step in job["steps"] if "run" in step]
    assert len(run_steps) >= 3, job_name
    for script in run_steps:
        assert not re.search(r"^\s*set\s+\+e\b", script, re.MULTILINE)
        # Bash sees a value substituted for a GitHub expression.
        script = re.sub(r"\$\{\{[^}]+\}\}", "RELEASE_TEST_VALUE", script)
        result = subprocess.run(
            ["bash", "-n"], input=script, text=True,
            capture_output=True,
        )
        assert result.returncode == 0, (
            job_name, result.stderr, script[:300]
        )
assert source.index("PASS_V131_FINAL_PREPUBLICATION_NATIVE_AND_STARTER") < source.index(
    "docker push \"$IMAGE\""
)
assert source.index("docker push \"$IMAGE\"") < source.index("gh release create")
assert source.index("gh release create") < source.index(
    "fresh-verify-and-publish:"
)
assert source.index("gh release edit \"$TAG\" --draft=false") > source.index(
    "fresh-verify-and-publish:"
)
assert source.index("gh issue close 34") > source.index(
    "gh release edit \"$TAG\" --draft=false"
)
print("PASS_V131_PUBLICATION_WORKFLOW_SOURCE_AND_BASH_GATES")
