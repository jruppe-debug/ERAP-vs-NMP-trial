# Execution log — handoff-2026-12-29 buildout

One entry per checkpoint. Append only; never rewrite a past entry.
Branch: `handoff-2026-12-29`, cut from `main` at `434b67bda7806fc064a304fc96f476d694fd039b`.

Gate policy in force (resolves the contradiction between the execution contract's
"do not proceed if a reproducibility gate fails" and "Stage 7 reproduces OR its
discrepancies are explicitly documented"):

- **Integrity gates block.** A hash mismatch, an overwrite of a differing file, an
  unreadable archive, or a derivation invented to force agreement with a historical
  output halts execution.
- **Reproducibility gates do not block.** A documented numeric or row-level
  discrepancy is a recorded scientific result; execution continues and the phase
  carries status `VALIDATION_REQUIRED`.

---

## C-1 — Repository preservation

Date: 2026-12-29

Commands:

    git checkout -b handoff-2026-12-29          # from main @ 434b67bd
    python recovery/preserve_snapshot.py

Outputs:

- `recovery/PRESERVATION_SNAPSHOT_2026-12-29.json`
- `recovery/OVERWRITE_AUDIT.tsv`

Findings:

- Branch `handoff-2026-12-29` created at `434b67bda7806fc064a304fc96f476d694fd039b`.
  Local `main` and `origin/main` are both at that commit and are untouched.
- Working tree at snapshot time: clean except for this checkpoint's own script.
  `.venv/` is gitignored and absent from the inventory.
- 253 tracked files inventoried with SHA256 and byte size.
- 12 recovery archives under `recovery/source_zips/`: all readable, all pass
  `ZipFile.testzip()`, each hashed.
- **Overwrite audit: 370 archive entries examined across all 12 archives —
  266 absent, 104 byte-identical to disk, 0 CONFLICT.** The C1 restore is therefore
  provably non-destructive: no archive entry differs from a file already on disk.
- All 10 designated irreplaceable artifacts present (handoff, prespecified TAPBP
  analysis, statistical plan, execution plan, full workflow, 34-row manifest,
  37-row Stage 6 registry, accession roles, Stage 3 design map, chat log references).

Tests: none applicable; this checkpoint writes no analysis code.

Unresolved: none.

---

## C-0 — Environment, dependency and test-state baseline (2026-12-29)

Commands:

```
python -m venv .venv
.venv/Scripts/python -m pip install -r integration/requirements.txt -r requirements.txt \
    openpyxl pyinstrument py-spy
.venv/Scripts/python -m pytest -q                     # pre-change state
.venv/Scripts/python -m pip install lxml
.venv/Scripts/python -m pytest -q                     # post-fix state
.venv/Scripts/python runtime/record_baseline.py
```

Outputs:

- `runtime/BASELINE_2026-12-29.json` — interpreter, platform, 41-package `pip freeze`,
  git HEAD, SHA256 of every file in the four input trees, and both test states.
- `integration/requirements.txt` — `openpyxl>=3.1` and `lxml>=4.9` appended.

Input trees hashed (file count / bytes):

| tree | files | bytes |
| --- | ---: | ---: |
| `data/downloads` | 17 | 114,161,939 |
| `cache` | 16 | 47,176,001 |
| `recovery/source_zips` | 12 | 74,516,335 |
| `data/manifests` | 2 | 48,144 |

Test state:

- **Pre-change: `1 failed, 37 passed in 12.72s`.** The single failure was
  `integration/tests/test_directdia_pivot_parser.py::test_detect_html_file`, raising
  `ImportError: Missing optional dependency 'lxml'` from pandas' HTML reader.
- Cause: `lxml` is a hard requirement of `pandas.read_html`, which that test exercises,
  but it was declared in neither requirements file. A dependency-completeness gap in the
  repository, not a defect in the test or in the code under test.
- **Post-fix: 38 tests, 0 failures, 0 errors, 0 skipped.** Classification of the
  inherited failure: **fixed**. No pre-existing failure remains unresolved, so every
  later checkpoint inherits a green suite and any new failure is attributable to it.

Method note: `record_baseline.py` takes its counts from `--junitxml`, not from the
terminal summary. pytest 9.2.0 emits no trailing "N passed" line when stdout is
captured, so scraping that line would have silently recorded an empty result.

A prior test run in this session used `python -I`, which strips the repository root
from `sys.path` and produced five spurious `ModuleNotFoundError: No module named
'integration'` collection errors. That was an operator error, not a repository defect;
the baseline above was taken without `-I`.

Tests: 38 passed, 0 failed.

Unresolved: none.

Also landed in C-0, as the machinery the contract's preservation and
source-of-truth rules need:

- `pyproject.toml` — the resolved union of the two requirements files, with ranges;
  the originals are left unchanged as the historical record of what each part declared.
  Declares no packages, so an accidental `pip install .` cannot shadow the working tree.
- `requirements.lock.txt` — exact pins from the working `.venv` (41 packages,
  Python 3.11.9, Windows AMD64), so a reproduction installs what the analysis ran on.
- `.claude/hooks/guard_destructive.py` + `integration/tests/test_guard_destructive.py` —
  the written rule against `git clean`, `git reset --hard`, `git stash`, bulk
  `git checkout .`, force-push, `git branch -D`, `rm -rf`, overwrite-enabled archive
  extraction, and writes to the six preserved artifacts, enforced before the shell runs
  instead of trusted to whoever reads the contract. Fails open by design: a crash in the
  guard must not wedge a shell, so any unexpected condition exits non-blocking.
  Registered as a `PreToolUse` Bash hook in `.claude/settings.json`; 46 tests cover
  both directions, since a guard that blocks everything is as broken as one that blocks
  nothing. A hook registration is read at session start, so it takes effect in the next
  session, not retroactively in the one that wrote it.
- `tools/status_ledger.py` → `reports/BUILD_STATUS.tsv` / `.md` — checkpoint status
  derived from git history and artifact presence, never from the narrative in this log.
  A checkpoint commit whose declared artifacts are missing reports PARTIAL rather than
  being taken at its word. First run: C-1 COMPLETE, C0 UNCOMMITTED, C1-C8 NOT_STARTED.

Test state including the new guard suite: 84 tests, 0 failures.

Delegation: `.claude/agents/stage-recovery-auditor.md` defines a read-only Sonnet
auditor for the C1 restore and the C4 reconstruction. Its purpose is to catch the one
failure this project cannot self-detect — a reconstruction adjusted until it agreed
with the historical output — by checking restores against `OVERWRITE_AUDIT.tsv` and
regenerated tables against the committed originals, without the ability to edit either.
