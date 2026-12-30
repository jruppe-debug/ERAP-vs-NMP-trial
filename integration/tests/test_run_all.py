"""The runner must not read a usage error as a blocked step.

argparse exits 2 on a missing argument, and so does a step that found its
input absent. Collapsing them would report a runner bug as a data gap, which
is the one reading that makes a defect look like a scientific limit.
"""

from __future__ import annotations

import subprocess
import sys

from integration import run_all


def test_every_step_names_a_real_module():
    for _, module, _ in run_all.STEPS:
        parts = module.split(".")
        path = run_all.REPO.joinpath(*parts).with_suffix(".py")
        assert path.exists(), module


def test_the_differential_steps_point_at_files_the_adapter_writes():
    for setting in ("minus50", "minus65"):
        args = run_all.differential_args(setting)
        canonical = run_all.REPO / args[args.index("--canonical") + 1]
        assert canonical.exists(), canonical


def test_a_usage_error_is_a_failure_not_a_blocked_step():
    result = subprocess.run(
        [sys.executable, "-m", "integration.differential"],
        cwd=run_all.REPO,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2
    assert "BLOCKED" not in (result.stdout + result.stderr)


def test_a_missing_input_says_blocked_on_exit_2():
    result = subprocess.run(
        [
            sys.executable, "-m", "integration.differential",
            "--canonical", "data/processed/does_not_exist.tsv",
            "--out", "reports/differential/unused.tsv",
            "--accession", "PXD000000",
        ],
        cwd=run_all.REPO,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2
    assert "BLOCKED" in result.stdout
