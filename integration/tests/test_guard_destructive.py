"""The preservation guard must refuse the destructive commands and nothing else.

A guard that blocks everything is as broken as a guard that blocks nothing: the
second loses the repository, the first stops the analysis. Both directions are
asserted here.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
GUARD = REPO / ".claude" / "hooks" / "guard_destructive.py"


def run_guard(payload: dict[str, object]) -> tuple[int, str]:
    proc = subprocess.run(
        [sys.executable, "-I", str(GUARD)],
        input=json.dumps(payload),
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    return proc.returncode, proc.stdout


def decision(command: str, tool: str = "Bash") -> str | None:
    """Return the guard's permissionDecision, or None when it stayed silent."""
    code, out = run_guard({"tool_name": tool, "tool_input": {"command": command}})
    assert code == 0, f"guard exited {code} for {command!r}; stdout={out!r}"
    if not out.strip():
        return None
    return json.loads(out)["hookSpecificOutput"]["permissionDecision"]


BLOCKED = [
    "git clean -fd",
    "git clean -xdf",
    "cd /repo && git clean -n -f",
    "git reset --hard",
    "git reset --hard origin/main",
    "git stash",
    "git stash push -m wip",
    "git checkout .",
    "git checkout -- .",
    "git restore .",
    "git push --force origin handoff-2026-12-29",
    "git push -f origin handoff-2026-12-29",
    "git branch -D handoff-2026-12-29",
    "rm -rf build",
    "rm -fr build",
    "unzip -o archive.zip",
    "tar -xzf a.tgz -o",
    "echo broken > docs/HANDOFF_2026-12-29.txt",
    "cat x >> reports/PRESPEC_TAPBP_2026-12-27.md",
    "sed -i s/34/37/ data/manifests/accession_manifest.tsv",
    "something | tee reports/integration/STATISTICAL_PLAN.md",
]

ALLOWED = [
    "git status",
    "git log --oneline -5",
    "git add recovery/ARCHIVE_INVENTORY.tsv",
    "git commit -m 'C1: restore stage 7'",
    "git push -u origin handoff-2026-12-29",
    "git push --force-with-lease origin handoff-2026-12-29",
    "git diff --stat",
    "git branch -d merged-branch",
    "git clean_up_helper.sh",  # not `git clean`
    "git checkout handoff-2026-12-29",
    "git restore --source=HEAD -- integration/pipeline.py",
    "rm obsolete.tmp",
    "rm -r build",  # recursive but not forced
    "unzip archive.zip -d staging/",
    "cat docs/HANDOFF_2026-12-29.txt",
    "grep -n ERAP1 reports/PRESPEC_TAPBP_2026-12-27.md",
    "wc -l data/manifests/accession_manifest.tsv",
    "python -m pytest -q",
    "python -m pip install -r requirements.lock.txt",
    "python tools/status_ledger.py",
    "python -m integration.pipeline run --phase 7",
    "echo done > reports/BUILD_STATUS.md",
]


@pytest.mark.parametrize("command", BLOCKED)
def test_destructive_commands_are_denied(command: str) -> None:
    assert decision(command) == "deny", f"guard let {command!r} through"


@pytest.mark.parametrize("command", ALLOWED)
def test_ordinary_commands_pass(command: str) -> None:
    assert decision(command) is None, f"guard wrongly blocked {command!r}"


def test_non_bash_tools_are_ignored() -> None:
    assert decision("git clean -fd", tool="Read") is None


def test_empty_stdin_is_not_an_error() -> None:
    proc = subprocess.run(
        [sys.executable, "-I", str(GUARD)],
        input="",
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0


def test_malformed_input_fails_open() -> None:
    """A broken guard must not wedge a shell: non-zero, non-2 exit lets it run."""
    code, _ = run_guard({"tool_name": "Bash", "tool_input": {"command": 12345}})
    assert code == 0

    proc = subprocess.run(
        [sys.executable, "-I", str(GUARD)],
        input="{not json",
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 1, "guard must fail open (exit 1), never block (exit 2)"
