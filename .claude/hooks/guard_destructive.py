"""Refuse the commands this repository's preservation rules forbid.

This repository is a recovery project: the only copy of several scientific
outputs is in the working tree, and some of it is untracked. A single
`git clean -fd` or `git reset --hard` ends the project. The rules against those
commands are written in the execution contract, but a written rule is advice to
whoever reads it. This hook is the same rule enforced before the shell runs.

Scope: blocks a small, explicit set of history- and file-destroying commands,
plus writes to the preserved artifacts. Everything else passes untouched.

Fail-open by design. Another session may be running a long analysis in this
same folder, and a crash in this guard must not wedge its shell. Any
unexpected condition here exits 0 and lets the command through: this is a
safety rail against an agent's slip, not a security boundary against an
attacker, and the cost of a false block is higher than the cost of a miss.
"""

from __future__ import annotations

import json
import re
import sys

# (compiled pattern, what to say instead). Patterns are matched against the
# whole command string, so they catch the command inside a `&&` chain too.
FORBIDDEN: list[tuple[re.Pattern[str], str]] = [
    (
        re.compile(r"\bgit\s+clean\b"),
        "git clean deletes untracked files. Several recovery artifacts in this "
        "repository are untracked and exist nowhere else. Inspect with "
        "`git clean -nd` (dry run) and delete specific paths by name if you must.",
    ),
    (
        re.compile(r"\bgit\s+reset\s+(--hard|--merge|--keep)\b"),
        "git reset --hard discards working-tree changes irreversibly. Use "
        "`git stash list`-free alternatives: commit to a scratch branch, or "
        "`git restore --source=HEAD -- <specific path>` for one named file.",
    ),
    (
        re.compile(r"\bgit\s+stash\b"),
        "git stash moves another session's uncommitted work out from under it. "
        "This working tree is shared. Commit your own files by name instead.",
    ),
    (
        re.compile(r"\bgit\s+(checkout|restore)\s+(--\s+)?\.(\s|$)"),
        "Bulk-discarding the working tree reverts files other sessions are "
        "writing. Name the single path you mean to revert.",
    ),
    (
        re.compile(r"\bgit\s+push\b.*(--force(?!-with-lease)\b|\s-f\b)"),
        "Force-push rewrites published history. Use --force-with-lease, and only "
        "on a branch no one else has pulled.",
    ),
    (
        re.compile(r"\bgit\s+branch\s+(-D|--delete\s+--force)\b"),
        "Force-deleting a branch can orphan unmerged checkpoint commits. Merge "
        "or tag it first, then delete with -d.",
    ),
    (
        re.compile(r"\brm\s+(-\w*[rR]\w*f|-\w*f\w*[rR])\b"),
        "Recursive force-delete. Delete named paths without -r, or move the "
        "directory aside instead of removing it.",
    ),
    (
        re.compile(r"\b(unzip|tar)\b(?![^|;&]*\b-n\b)[^|;&]*\s-o\b"),
        "Extracting with overwrite enabled destroys any differing file already "
        "on disk. Extract to a staging directory and reconcile explicitly; "
        "recovery/OVERWRITE_AUDIT.tsv records what would collide.",
    ),
]

# Files whose content is the historical record. A redirect or in-place edit
# targeting one of these is refused; reading them is untouched.
PROTECTED = [
    "docs/HANDOFF_2026-12-29.txt",
    "reports/PRESPEC_TAPBP_2026-12-27.md",
    "data/manifests/accession_manifest.tsv",
    "reports/integration/stage6/stage6_accession_registry.tsv",
    "reports/integration/STATISTICAL_PLAN.md",
    "reports/integration/EXECUTION_PLAN.md",
]

# `> path`, `>> path`, `tee path`, `sed -i ... path`, `truncate ... path`.
WRITE_FORMS = (
    r">>?\s*['\"]?(?:\./)?{p}",
    r"\btee\b[^|;&]*['\"]?(?:\./)?{p}",
    r"\bsed\b[^|;&]*-i[^|;&]*['\"]?(?:\./)?{p}",
    r"\btruncate\b[^|;&]*['\"]?(?:\./)?{p}",
)


def deny(reason: str) -> None:
    """Emit a PreToolUse deny decision and exit successfully.

    The JSON `hookSpecificOutput` form is used rather than exit code 2: the
    top-level `decision`/`reason` fields are deprecated, and this form carries
    the explanation to the model as a permission decision rather than as a
    tool error.
    """
    json.dump(
        {
            "hookSpecificOutput": {
                "hookEventName": "PreToolUse",
                "permissionDecision": "deny",
                "permissionDecisionReason": reason,
            }
        },
        sys.stdout,
    )
    sys.stdout.write("\n")
    sys.exit(0)


def main() -> int:
    raw = sys.stdin.read()
    if not raw.strip():
        return 0

    payload = json.loads(raw)
    if payload.get("tool_name") != "Bash":
        return 0

    command = payload.get("tool_input", {}).get("command", "")
    if not isinstance(command, str) or not command.strip():
        return 0

    for pattern, guidance in FORBIDDEN:
        if pattern.search(command):
            deny(
                f"Blocked by the repository preservation rules "
                f"(.claude/hooks/guard_destructive.py).\n\n{guidance}\n\n"
                f"If this is genuinely required, ask the user to run it themselves."
            )

    for rel in PROTECTED:
        escaped = re.escape(rel)
        for form in WRITE_FORMS:
            if re.search(form.format(p=escaped), command):
                deny(
                    f"`{rel}` is a preserved historical artifact and this command "
                    f"writes to it. Reading it is fine; changing it is not. "
                    f"Write your result to a new file and record the difference."
                )

    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except SystemExit:
        raise
    except (json.JSONDecodeError, OSError, UnicodeDecodeError, re.error) as exc:
        # Fail open, loudly. Exit 1 is a non-blocking error: Claude Code shows
        # the message and lets the command run, which is the behaviour we want
        # when the guard itself is broken.
        print(f"guard_destructive.py could not evaluate this command: {exc}", file=sys.stderr)
        raise SystemExit(1) from exc
