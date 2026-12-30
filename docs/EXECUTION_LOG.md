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

## C1 — Recovery: Stage 7 restored and re-run (2026-12-29)

Status: **COMPLETE**. Stage 7 reproduces.

### Inventory before extraction

`python recovery/inventory_archives.py` → `recovery/ARCHIVE_INVENTORY.tsv`.
12 archives, 480 entries (370 files), every one CRC-verified by `testzip()`.
Each row carries the entry's SHA256 computed from the archive's own bytes, so a
restored file can later be checked against its archive without trusting the
archive's `SHA256SUMS.txt`.

### Restore

`python recovery/restore_overlays.py` →
`AACR-Stage7-Integration-Overlay-2026-12-29.zip: 30 files (absent=30 identical=0 CONFLICT=0)`,
`restored 30 files, verified by SHA256 after writing`.

The script plans first and writes second: every entry is classified and every
hash checked against the archive's `SHA256SUMS.txt` before a byte is written, so
a bad archive aborts with the working tree untouched. Files are written with an
exclusive create (`open(..., "xb")`), which makes an overwrite impossible rather
than merely unintended. `recovery/RESTORE_CONFLICTS.tsv` is written on every run
and is empty, which is the evidence that nothing was replaced.

Three package-level files (`README_STAGE7.md`, `SHA256SUMS.txt`,
`STAGE7_PACKAGE_MANIFEST.txt`) would have landed in the repository root. They
went to `recovery/overlay_docs/AACR-Stage7-Integration-Overlay-2026-12-29/`
instead. The archive itself is untouched in `recovery/source_zips/`.

### Re-run, as a separate operation

Restoration did not execute anything. The re-run was invoked afterwards against
an isolated root outside the repository, so the restored originals could not be
overwritten by their own regeneration:

    python integration/stage7/run_stage7_integration.py --root <staging>

22.1 s. Inputs: `reports/integration/sdrf_design_rows.tsv`,
`data/downloads/PXD054491/Peptide_List_PartI.txt`,
`data/downloads/PXD054494/Peptide_List_PartII.txt`, the two PXD060572 DIA-NN
matrices, `data/manifests/accession_manifest.tsv`,
`reports/integration/stage6/stage6_accession_registry.tsv`. 19 outputs.

### Reproduction verdict

`python tools/compare_tables.py --original reports/stage7 --candidate <staging>/reports/stage7
 --key peptide_sequence,accession,contrast` → **18/18 tables agree**.
Recorded in `reports/stage7/STAGE7_REPRODUCTION_2026-12-29.json`.

Agreement here means: identical key sets, identical values in every text and
categorical column, and every numeric column equal within 1e-9 relative /
1e-12 absolute. 134,000 compared rows across the 18 tables, no row present in
one table and absent from the other, no column added or dropped. The two
non-generated files in `reports/stage7/` (`BUILDOUT_ROADMAP.md`,
`STAGE7_FIRST_PASS_FINDINGS.md`) are prose and are not regenerated.

The four published contrasts reproduce exactly as
`docs/HANDOFF_2026-12-29.txt` §3 records them:

| accession | contrast | peptides | gained | lost | retained |
|---|---|---|---|---|---|
| PXD054491 | WT_ERAP1i_vs_WT_DMSO | 614 | 22 | 133 | 417 |
| PXD054491 | ERAP1_KO_vs_WT_DMSO  | 614 | 44 | 70  | 480 |
| PXD054494 | WT_ERAP1i_vs_WT_DMSO | 441 | 29 | 51  | 306 |
| PXD054494 | ERAP1_KO_vs_WT_DMSO  | 441 | 41 | 61  | 296 |

Minimum `intensity_q_bh` = 0.5287, minimum `detection_q_bh` = 1.0. Nothing is
significant after BH, in agreement with the handoff. The gained/lost/retained
labels are descriptive categories, not discoveries; the remaining rows per
contrast are `not_detected` (42, 20, 55, 43).

This satisfies C7 item 5 ahead of schedule. C7 re-asserts it through the
pipeline runner rather than re-deriving it.

### What is gone

`recovery/UNRECOVERED.md`. The Stage 8 generator is not in the repository and
not in any of the 480 archive entries. Its outputs survive; its method does not.
C4 therefore treats the Stage 8 tables as reference artifacts and will leave
anything underivable explicitly unresolved.

### Comparator

`tools/compare_tables.py` is the acceptance instrument for C1 and C4, so it is
tested before it is trusted: `integration/tests/test_compare_tables.py`,
15 tests, each one a way the comparison could wrongly report agreement. Two real
defects were found and fixed by those tests before any comparison was believed —
rows present only in the candidate were not counted against agreement, and an
unusable key column was reported as if rows had been matched by key when they
had been matched by position.

`integration/tests/test_stage7_restoration.py` (9 tests) locks the restore: the
two tables the later stages read exist, the conflict log is empty, every
restored file still hashes to its archive entry, the four contrast counts hold,
and no BH q-value drops below 0.05 without someone noticing.

### Tests

`pytest -q` → 108 passed, 0 failed. (C-0 baseline was 84.)

### Open, carried to C7

- PXD054491/494 inhibitor-contrast concordance is weak (171 shared peptides,
  78 same-direction, Spearman ≈ 0.09). Normalization artifact or real
  heterogeneity is not yet decided.
- Quantity `1` is treated as floor-like on a provisional reading. Not yet
  confirmed against the publication methods.
- The PXD060572 source bridge is condition-level and cross-accession. 1055
  bridge rows, of which the KO contrast carries source annotation for 103.
