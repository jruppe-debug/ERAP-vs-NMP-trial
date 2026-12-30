---
name: checkpoint
description: Close out a buildout checkpoint in this repository - verify the work, regenerate the derived status ledger, commit, push, and confirm the push actually landed. Use when finishing a checkpoint (C-1 through C8), when asked to commit or push buildout work, or when asked what state the buildout is in.
---

# Closing a checkpoint

A checkpoint is complete when the repository proves it, not when the work feels
done. Run these steps in order. A step that fails stops the checkpoint; it does
not get noted and skipped.

## 1. Inspect before you change anything

```
git status --porcelain
git log --oneline main..HEAD
```

Another session may share this working tree. Identify which uncommitted entries
are yours. You will stage those by name and nothing else.

## 2. Run the tests

```
.venv/Scripts/python -m pytest -q
```

Without `-I`. Isolated mode strips the current directory from `sys.path` and the
suite fails at collection with `ModuleNotFoundError: No module named
'integration'` — a flag artifact, not a regression.

A failure is a result. Record it and stop; do not commit over it and do not
delete the test.

## 3. Regenerate the derived status

```
.venv/Scripts/python tools/status_ledger.py
```

This reads the filesystem and git and writes `reports/BUILD_STATUS.md` and
`reports/BUILD_STATUS.tsv`. It exits non-zero if a protected file has been
modified. Read its output before continuing:

- `PARTIAL` means a checkpoint commit exists but artifacts it declared are
  missing. The commit claims something the filesystem does not support. Fix the
  artifacts or correct the declaration in `tools/status_ledger.py`.
- `NEVER_RUN` under Tests is not a pass.
- Any protected-file violation stops the checkpoint. Reconcile it explicitly;
  never resolve it by taking the newer file.

## 4. Audit before committing, not after

For a recovery or reconstruction step, run the `stage-recovery-auditor` agent.
For anything producing a number that could reach the abstract, run the
`scientific-auditor` agent. Their findings are addressed before the commit, so
the history does not record a result that was already known to be unsupported.

## 5. Write the log entry

Append to `docs/EXECUTION_LOG.md`: the checkpoint id, the commands run, the
outputs produced, the tests and their result, the findings, and what is
unresolved. Write what happened, including what did not work. The log is the
narrative; `reports/BUILD_STATUS.md` is the evidence, and where they disagree
the evidence is right.

## 6. Commit by name

```
git add <each path you changed>
git commit -m "C<n>: <what this checkpoint established>"
```

Never `git add -A` or `git add .` in this repository: it sweeps up another
session's in-flight files and untracked recovery material. Stage paths
explicitly.

Never commit: raw instrument files, patient-level data, credentials, `.venv`,
or anything over GitHub's file-size limit.

## 7. Push, then verify the push

```
git push -u origin handoff-2026-12-29
git rev-parse HEAD
git rev-parse origin/handoff-2026-12-29
```

The two hashes must match. `git push` reporting success is not confirmation
that the remote advanced — read the hashes.

`main` must remain untouched throughout. Confirm:

```
git rev-parse main origin/main
```

Both must still equal `434b67bda7806fc064a304fc96f476d694fd039b`.

## 8. Report

State the checkpoint id, the commit SHA, the files changed, the test result
with its numbers, the commands run, what was produced, any measurement taken,
what you found, and what is unresolved. Name the next checkpoint.

Do not report a checkpoint as complete when its artifacts are absent, its tests
did not run, or its push was not verified. A reproducible BLOCKED state is a
better result than an unsupported claim of progress.
