"""Derive buildout status from the repository, not from narrative.

`docs/EXECUTION_LOG.md` is written by whoever is doing the work, so it records
what an agent believed. This script records only what is on disk and in git:
which checkpoint commits exist, which declared artifacts are present, how large
they are, whether the installed environment still matches the lockfile, and what
the last test run concluded. If the two disagree, this file is the one to trust.

Run:
    python tools/status_ledger.py

Writes reports/BUILD_STATUS.tsv (machine-readable) and reports/BUILD_STATUS.md
(the same facts, readable). Reads the repository; writes nothing else.
"""

from __future__ import annotations

import csv
import json
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
OUT_TSV = REPO / "reports" / "BUILD_STATUS.tsv"
OUT_MD = REPO / "reports" / "BUILD_STATUS.md"

# What each checkpoint is required to leave behind. Presence of these files is
# the evidence that a checkpoint ran; a checkpoint commit with missing artifacts
# is reported as PARTIAL rather than taken at its word.
CHECKPOINT_ARTIFACTS: dict[str, list[str]] = {
    "C-1": [
        "recovery/preserve_snapshot.py",
        "recovery/PRESERVATION_SNAPSHOT_2026-12-29.json",
        "recovery/OVERWRITE_AUDIT.tsv",
        "docs/EXECUTION_LOG.md",
    ],
    "C0": [
        "runtime/BASELINE_2026-12-29.json",
        "pyproject.toml",
        "uv.lock",
        "requirements.lock.txt",
    ],
    "C1": [
        "recovery/ARCHIVE_INVENTORY.tsv",
        "recovery/RESTORE_CONFLICTS.tsv",
        "recovery/UNRECOVERED.md",
        "integration/stage7/run_stage7_integration.py",
        "reports/stage7/ERAP1_all_accession_differential_elution.tsv",
        "reports/stage7/ERAP1_peptide_source_proteome_link.tsv",
    ],
    "C2": [
        "integration/registry/reconcile_registry.py",
        "data/manifests/CANONICAL_REGISTRY.tsv",
        "data/manifests/fetch_log.tsv",
        "integration/tests/test_registry_reconciliation.py",
    ],
    "C3": [
        "integration/pipeline.py",
        "reports/PHASE_STATUS.tsv",
        "integration/tests/test_pipeline_gates.py",
    ],
    "C4": [
        "jobs/stage8_project_integration.py",
        "reports/stage8/IRREPRODUCIBLE_COLUMNS.md",
    ],
    "C5": [
        "integration/adapters/pxd060572_adapter.py",
        "integration/adapters/pxd061731_adapter.py",
        "integration/adapters/pxd054097_adapter.py",
        "integration/qc/qc_gates.py",
    ],
    "C6": [
        "tools/profile_stage.py",
        "reports/perf/PERF_REPORT.md",
        "integration/tests/test_perf_equivalence.py",
    ],
    "C7": [
        "reports/stage9/SOURCE_PROTEIN_DECISION.md",
        "reports/prespec_tapbp",
    ],
    "C8": [
        "docs/THESIS_FRAME.md",
        "reports/PHASE_COMPLETION_SUMMARY.md",
    ],
}

# Files that must never change. A non-empty diff against HEAD here is a
# preservation-rule violation, not a status line.
PROTECTED: list[str] = [
    "docs/HANDOFF_2026-12-29.txt",
    "reports/PRESPEC_TAPBP_2026-12-27.md",
    "data/manifests/accession_manifest.tsv",
    "reports/integration/stage6/stage6_accession_registry.tsv",
    "reports/integration/STATISTICAL_PLAN.md",
    "reports/integration/EXECUTION_PLAN.md",
]


def git(*args: str) -> tuple[int, str]:
    """Run git in the repository. Returns (returncode, stripped stdout)."""
    proc = subprocess.run(
        ["git", *args],
        cwd=REPO,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    return proc.returncode, proc.stdout.strip()


def git_facts() -> dict[str, object]:
    _, branch = git("rev-parse", "--abbrev-ref", "HEAD")
    _, head = git("rev-parse", "HEAD")
    _, subject = git("log", "-1", "--pretty=%s")
    _, status = git("status", "--porcelain")
    rc_up, upstream = git("rev-parse", "--abbrev-ref", "--symbolic-full-name", "@{u}")

    if rc_up == 0 and upstream:
        _, counts = git("rev-list", "--left-right", "--count", f"{upstream}...HEAD")
        parts = counts.split()
        behind, ahead = (parts + ["?", "?"])[:2]
        pushed = ahead == "0"
    else:
        upstream, behind, ahead, pushed = "", "", "", False

    _, main_sha = git("rev-parse", "main")
    _, origin_main_sha = git("rev-parse", "origin/main")

    return {
        "branch": branch,
        "head": head,
        "head_subject": subject,
        "dirty_files": [ln for ln in status.splitlines() if ln.strip()],
        "upstream": upstream,
        "ahead": ahead,
        "behind": behind,
        "pushed": pushed,
        "main": main_sha,
        "origin_main": origin_main_sha,
        "main_matches_origin": bool(main_sha) and main_sha == origin_main_sha,
    }


def checkpoint_commits() -> dict[str, str]:
    """Map checkpoint id -> short SHA, from commit subjects on main..HEAD."""
    _, log = git("log", "main..HEAD", "--pretty=%h\t%s")
    found: dict[str, str] = {}
    for line in log.splitlines():
        if "\t" not in line:
            continue
        sha, subject = line.split("\t", 1)
        match = re.match(r"\s*(C-?\d+)\b", subject)
        if match:
            found.setdefault(match.group(1), sha)
    return found


def artifact_rows() -> list[dict[str, str]]:
    commits = checkpoint_commits()
    rows: list[dict[str, str]] = []

    for checkpoint, paths in CHECKPOINT_ARTIFACTS.items():
        present = 0
        for rel in paths:
            target = REPO / rel
            if target.is_dir():
                members = [p for p in target.rglob("*") if p.is_file()]
                exists = bool(members)
                size = sum(p.stat().st_size for p in members)
            elif target.is_file():
                exists = True
                size = target.stat().st_size
            else:
                exists = False
                size = 0

            if exists:
                present += 1
                mtime = datetime.fromtimestamp(
                    target.stat().st_mtime, tz=timezone.utc
                ).strftime("%Y-%m-%dT%H:%M:%SZ")
            else:
                mtime = ""

            rows.append(
                {
                    "checkpoint": checkpoint,
                    "commit": commits.get(checkpoint, ""),
                    "artifact": rel,
                    "present": "yes" if exists else "no",
                    "bytes": str(size),
                    "modified_utc": mtime,
                    "checkpoint_status": "",
                }
            )

        # A commit without its artifacts is PARTIAL; artifacts without a commit
        # mean work is done but uncommitted, which is a different problem.
        if checkpoint in commits:
            status = "COMPLETE" if present == len(paths) else "PARTIAL"
        elif present == len(paths):
            status = "UNCOMMITTED"
        elif present:
            status = "IN_PROGRESS"
        else:
            status = "NOT_STARTED"

        for row in rows:
            if row["checkpoint"] == checkpoint:
                row["checkpoint_status"] = status

    return rows


def _uv_lock_versions() -> dict[str, set[str]]:
    """Every version uv.lock resolves per package, across all marker forks.

    requires-python spans two minor versions, so numpy, scipy and contourpy each
    resolve twice. A package is only drifted if the installed version matches none
    of its forks.
    """
    import tomllib

    lock = REPO / "uv.lock"
    if not lock.exists():
        return {}
    data = tomllib.loads(lock.read_text(encoding="utf-8"))
    out: dict[str, set[str]] = {}
    for pkg in data.get("package", []):
        name = str(pkg.get("name", "")).lower().replace("_", "-")
        version = str(pkg.get("version", ""))
        if name and version:
            out.setdefault(name, set()).add(version)
    return out


def _export_pins() -> dict[str, set[str]]:
    """Versions named by the pip fallback export, keyed by package."""
    export = REPO / "requirements.lock.txt"
    if not export.exists():
        return {}
    out: dict[str, set[str]] = {}
    for raw in export.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or line.startswith("--"):
            continue
        token = line.split()[0]
        if "==" not in token:
            continue
        name, version = token.split("==", 1)
        out.setdefault(name.lower().replace("_", "-"), set()).add(version)
    return out


def lockfile_drift() -> dict[str, object]:
    """Compare the running interpreter's installed set against uv.lock."""
    pinned = _uv_lock_versions()
    if not pinned:
        return {"state": "NO_LOCKFILE", "missing": [], "extra": [], "changed": []}

    from importlib.metadata import distributions

    installed: dict[str, str] = {}
    for dist in distributions():
        name = dist.metadata["Name"]
        if name:
            installed[name.lower().replace("_", "-")] = dist.version

    # package = false, so the project is locked for metadata but never installed.
    pinned.pop("erap-vs-nmp-trial", None)

    # A pip-built venv carries these; a uv-built one does not. Either way they are
    # bootstrap furniture, not dependencies, so counting them would park this check
    # at DRIFTED permanently and make it noise nobody reads.
    bootstrap = {"pip", "setuptools", "wheel", "uv"}

    missing = sorted(set(pinned) - set(installed))
    extra = sorted(set(installed) - set(pinned) - bootstrap)
    changed = sorted(
        f"{n}: lock {sorted(pinned[n])} != installed {installed[n]}"
        for n in set(pinned) & set(installed)
        if installed[n] not in pinned[n]
    )

    # The export is generated from uv.lock; if it disagrees, it was hand-edited or
    # left behind by a lock update, and anyone installing from it gets a different
    # environment than the one recorded here.
    export = _export_pins()
    stale = sorted(
        f"{n}: export {sorted(export[n])} not in lock {sorted(pinned.get(n, set()))}"
        for n in export
        if not export[n] <= pinned.get(n, set())
    )

    if missing or extra or changed:
        state = "DRIFTED"
    elif stale:
        state = "EXPORT_STALE"
    else:
        state = "MATCHES_LOCKFILE"
    return {
        "state": state,
        "missing": missing,
        "extra": extra,
        "changed": changed + stale,
    }


def last_test_run() -> dict[str, object]:
    """Read pytest's own cache. Absent cache means no run, not a pass."""
    cache = REPO / ".pytest_cache" / "v" / "cache"
    nodeids = cache / "nodeids"
    lastfailed = cache / "lastfailed"

    if not nodeids.exists():
        return {"state": "NEVER_RUN", "collected": 0, "failed": 0, "failing": []}

    try:
        collected = len(json.loads(nodeids.read_text(encoding="utf-8")))
    except (json.JSONDecodeError, OSError) as exc:
        return {"state": f"UNREADABLE: {exc}", "collected": 0, "failed": 0, "failing": []}

    failing: list[str] = []
    if lastfailed.exists():
        try:
            failing = sorted(json.loads(lastfailed.read_text(encoding="utf-8")))
        except (json.JSONDecodeError, OSError) as exc:
            return {
                "state": f"UNREADABLE: {exc}",
                "collected": collected,
                "failed": 0,
                "failing": [],
            }

    mtime = datetime.fromtimestamp(nodeids.stat().st_mtime, tz=timezone.utc)
    return {
        "state": "FAILING" if failing else "PASSING",
        "collected": collected,
        "failed": len(failing),
        "failing": failing,
        "last_run_utc": mtime.strftime("%Y-%m-%dT%H:%M:%SZ"),
    }


def protected_file_check() -> list[str]:
    """Names of protected files modified relative to HEAD."""
    violations: list[str] = []
    for rel in PROTECTED:
        if not (REPO / rel).exists():
            violations.append(f"{rel}: MISSING")
            continue
        rc, out = git("diff", "--name-only", "HEAD", "--", rel)
        if rc == 0 and out:
            violations.append(f"{rel}: MODIFIED in working tree")
    return violations


def stage_output_sizes() -> list[tuple[str, int, int]]:
    """(directory, file count, total bytes) for each reports/stage* directory."""
    out: list[tuple[str, int, int]] = []
    reports = REPO / "reports"
    if not reports.is_dir():
        return out
    for d in sorted(p for p in reports.iterdir() if p.is_dir()):
        files = [p for p in d.rglob("*") if p.is_file()]
        out.append((f"reports/{d.name}", len(files), sum(p.stat().st_size for p in files)))
    return out


def main() -> int:
    generated = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    g = git_facts()
    rows = artifact_rows()
    drift = lockfile_drift()
    tests = last_test_run()
    violations = protected_file_check()
    stages = stage_output_sizes()

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_TSV.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "checkpoint",
                "checkpoint_status",
                "commit",
                "artifact",
                "present",
                "bytes",
                "modified_utc",
            ],
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)

    statuses: dict[str, str] = {}
    for row in rows:
        statuses[row["checkpoint"]] = row["checkpoint_status"]

    lines: list[str] = []
    lines.append("# Build status")
    lines.append("")
    lines.append(
        "Derived from the working tree and git history by `tools/status_ledger.py`. "
        "Every value here is measured, not asserted. Regenerate before trusting it; "
        "where this disagrees with `docs/EXECUTION_LOG.md`, this file is correct."
    )
    lines.append("")
    lines.append(f"Generated: {generated}")
    lines.append("")

    lines.append("## Git")
    lines.append("")
    lines.append(f"- branch: `{g['branch']}` at `{str(g['head'])[:8]}` — {g['head_subject']}")
    if g["upstream"]:
        pushed = "yes" if g["pushed"] else f"no, {g['ahead']} commit(s) unpushed"
        lines.append(f"- upstream `{g['upstream']}`: pushed: {pushed}")
    else:
        lines.append(
            "- upstream: **none configured** — nothing on this branch exists on GitHub. "
            "`git push -u origin " + str(g["branch"]) + "` publishes it."
        )
    lines.append(
        f"- `main` at `{str(g['main'])[:8]}`, `origin/main` at `{str(g['origin_main'])[:8]}`: "
        + ("unchanged, as required" if g["main_matches_origin"] else "**DIVERGED**")
    )
    dirty = g["dirty_files"]
    assert isinstance(dirty, list)
    if dirty:
        lines.append(f"- working tree: {len(dirty)} uncommitted entr(y/ies)")
        for entry in dirty[:20]:
            lines.append(f"  - `{entry}`")
    else:
        lines.append("- working tree: clean")
    lines.append("")

    lines.append("## Checkpoints")
    lines.append("")
    lines.append("| Checkpoint | Status | Commit | Artifacts present |")
    lines.append("| --- | --- | --- | --- |")
    for checkpoint in CHECKPOINT_ARTIFACTS:
        declared = [r for r in rows if r["checkpoint"] == checkpoint]
        have = sum(1 for r in declared if r["present"] == "yes")
        commit = declared[0]["commit"] if declared else ""
        lines.append(
            f"| {checkpoint} | {statuses.get(checkpoint, 'NOT_STARTED')} | "
            f"`{commit or '—'}` | {have}/{len(declared)} |"
        )
    lines.append("")
    lines.append(
        "`UNCOMMITTED` means every declared artifact exists but no checkpoint commit "
        "carries it. `PARTIAL` means a checkpoint commit exists but artifacts it "
        "declared are missing — that is a claim the filesystem does not support."
    )
    lines.append("")

    missing = [r for r in rows if r["present"] == "no"]
    if missing:
        lines.append("### Declared but absent")
        lines.append("")
        for row in missing:
            lines.append(f"- `{row['artifact']}` ({row['checkpoint']})")
        lines.append("")

    lines.append("## Preservation")
    lines.append("")
    if violations:
        lines.append("**PROTECTED FILES TOUCHED — stop and reconcile before committing:**")
        lines.append("")
        for v in violations:
            lines.append(f"- {v}")
    else:
        lines.append(f"All {len(PROTECTED)} protected files present and unmodified against HEAD.")
    lines.append("")

    lines.append("## Environment")
    lines.append("")
    lines.append(f"- interpreter running this check: {sys.version.split()[0]} (`{sys.executable}`)")
    lines.append(f"- lockfile: {drift['state']}")
    for key in ("missing", "extra", "changed"):
        items = drift[key]
        assert isinstance(items, list)
        if items:
            lines.append(f"  - {key} ({len(items)}): {', '.join(items[:12])}")
    lines.append("")

    lines.append("## Tests")
    lines.append("")
    lines.append(f"- state: {tests['state']}")
    if tests["state"] == "NEVER_RUN":
        lines.append(
            "  - No pytest cache in this clone. This is **not** a pass: no test has run here."
        )
    else:
        lines.append(f"- collected: {tests['collected']}, failing: {tests['failed']}")
        lines.append(f"- last run: {tests.get('last_run_utc', 'unknown')}")
        failing = tests["failing"]
        assert isinstance(failing, list)
        for node in failing[:20]:
            lines.append(f"  - `{node}`")
    lines.append("")

    lines.append("## Report directories")
    lines.append("")
    lines.append("| Directory | Files | Bytes |")
    lines.append("| --- | ---: | ---: |")
    for name, count, size in stages:
        lines.append(f"| `{name}` | {count} | {size:,} |")
    lines.append("")

    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"wrote {OUT_TSV.relative_to(REPO)} ({len(rows)} rows)")
    print(f"wrote {OUT_MD.relative_to(REPO)}")
    for checkpoint in CHECKPOINT_ARTIFACTS:
        print(f"  {checkpoint:5s} {statuses.get(checkpoint, 'NOT_STARTED')}")
    if violations:
        print("PROTECTED FILE VIOLATIONS:", *violations, sep="\n  ")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
