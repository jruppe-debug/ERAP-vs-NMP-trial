"""Run the six scientific stages in order, from committed inputs.

Each step is a module that already runs on its own; this only fixes the order
and reports what each one did. A step that cannot run prints BLOCKED and the
command that would unblock it, and the run continues, because a missing
download is not a result and must not stop the stages that do not depend on it.

Exit status is the number of steps that failed outright. BLOCKED is not a
failure.
"""

from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

PROCESSED = "data/processed"
DIFFERENTIAL = "reports/differential"


def differential_args(setting: str) -> list[str]:
    return [
        "--canonical", f"{PROCESSED}/PXD066995/canonical/PXD066995_{setting}_canonical.tsv",
        "--out", f"{DIFFERENTIAL}/PXD066995_{setting}_differential.tsv",
        "--accession", "PXD066995",
    ]


STEPS = (
    ("1 ingest   PXD066995 DirectDIA", "integration.adapters.spectronaut_pivot_adapter", []),
    ("1 ingest   PXD060572 DIA-NN", "integration.adapters.diann_matrix_adapter", []),
    ("1 ingest   PXD061731 PEAKS", "integration.adapters.peaks_adapter", []),
    ("1 ingest   PXD055207 Progenesis", "integration.adapters.progenesis_adapter", []),
    ("1 ingest   PXD054417 DIA-NN long", "integration.adapters.diann_long_adapter", []),
    ("2 differential PXD066995 CV-50", "integration.differential", differential_args("minus50")),
    ("2 differential PXD066995 CV-65", "integration.differential", differential_args("minus65")),
    ("2 differential PXD054417 IFN-gamma", "integration.differential", [
        "--canonical", PROCESSED + "/PXD054417/PXD054417_canonical.tsv",
        "--out", DIFFERENTIAL + "/PXD054417_differential.tsv",
        "--accession", "PXD054417",
    ]),
    ("3 design capacity (power floor)", "integration.power", []),
    ("3 factorial PXD055207", "integration.factorial", []),
    ("4 pathway over-representation", "integration.pathways", []),
    ("5 cross-axis evidence ledger", "integration.synthesis", []),
    ("6 figures", "integration.figures", []),
)


def run(module: str, args: list[str]) -> tuple[int, str, float]:
    started = time.monotonic()
    result = subprocess.run(
        [sys.executable, "-m", module] + args,
        cwd=REPO,
        capture_output=True,
        text=True,
    )
    return result.returncode, (result.stdout + result.stderr).strip(), time.monotonic() - started


def main() -> int:
    failed = 0
    blocked = 0
    for label, module, args in STEPS:
        code, output, seconds = run(module, args)
        if code == 0:
            state = "ok"
        elif code == 2 and "BLOCKED" in output:
            # argparse also exits 2 on a usage error. A step that was never
            # given its arguments has failed; only a step that said so is
            # blocked, and the two must not be read as the same thing.
            state = "BLOCKED"
            blocked += 1
        else:
            state = "FAILED"
            failed += 1
        print(f"[{state:>7}] {label}  ({seconds:.1f}s)")
        for line in output.splitlines():
            print("          " + line)
    print(f"\n{len(STEPS)} steps: {len(STEPS) - failed - blocked} ok, "
          f"{blocked} blocked, {failed} failed")
    return failed


if __name__ == "__main__":
    sys.exit(main())
