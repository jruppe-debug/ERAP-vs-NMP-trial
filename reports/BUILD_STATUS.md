# Build status

Derived from the working tree and git history by `tools/status_ledger.py`. Every value here is measured, not asserted. Regenerate before trusting it; where this disagrees with `docs/EXECUTION_LOG.md`, this file is correct.

Generated: 2026-12-30T01:03:50Z

## Git

- branch: `handoff-2026-12-29` at `97f8093d` — C-1: repository preservation snapshot and overwrite audit
- upstream: **none configured** — nothing on this branch exists on GitHub. `git push -u origin handoff-2026-12-29` publishes it.
- `main` at `434b67bd`, `origin/main` at `434b67bd`: unchanged, as required
- working tree: 9 uncommitted entr(y/ies)
  - `M  docs/EXECUTION_LOG.md`
  - `M  integration/requirements.txt`
  - `A  runtime/BASELINE_2026-12-29.json`
  - `A  runtime/record_baseline.py`
  - `?? .claude/`
  - `?? integration/tests/test_guard_destructive.py`
  - `?? pyproject.toml`
  - `?? requirements.lock.txt`
  - `?? tools/`

## Checkpoints

| Checkpoint | Status | Commit | Artifacts present |
| --- | --- | --- | --- |
| C-1 | COMPLETE | `97f8093` | 4/4 |
| C0 | UNCOMMITTED | `—` | 3/3 |
| C1 | NOT_STARTED | `—` | 0/6 |
| C2 | NOT_STARTED | `—` | 0/4 |
| C3 | NOT_STARTED | `—` | 0/3 |
| C4 | NOT_STARTED | `—` | 0/2 |
| C5 | NOT_STARTED | `—` | 0/4 |
| C6 | NOT_STARTED | `—` | 0/3 |
| C7 | NOT_STARTED | `—` | 0/2 |
| C8 | NOT_STARTED | `—` | 0/2 |

`UNCOMMITTED` means every declared artifact exists but no checkpoint commit carries it. `PARTIAL` means a checkpoint commit exists but artifacts it declared are missing — that is a claim the filesystem does not support.

### Declared but absent

- `recovery/ARCHIVE_INVENTORY.tsv` (C1)
- `recovery/RESTORE_CONFLICTS.tsv` (C1)
- `recovery/UNRECOVERED.md` (C1)
- `integration/stage7/run_stage7_integration.py` (C1)
- `reports/stage7/ERAP1_all_accession_differential_elution.tsv` (C1)
- `reports/stage7/ERAP1_peptide_source_proteome_link.tsv` (C1)
- `integration/registry/reconcile_registry.py` (C2)
- `data/manifests/CANONICAL_REGISTRY.tsv` (C2)
- `data/manifests/fetch_log.tsv` (C2)
- `integration/tests/test_registry_reconciliation.py` (C2)
- `integration/pipeline.py` (C3)
- `reports/PHASE_STATUS.tsv` (C3)
- `integration/tests/test_pipeline_gates.py` (C3)
- `jobs/stage8_project_integration.py` (C4)
- `reports/stage8/IRREPRODUCIBLE_COLUMNS.md` (C4)
- `integration/adapters/pxd060572_adapter.py` (C5)
- `integration/adapters/pxd061731_adapter.py` (C5)
- `integration/adapters/pxd054097_adapter.py` (C5)
- `integration/qc/qc_gates.py` (C5)
- `tools/profile_stage.py` (C6)
- `reports/perf/PERF_REPORT.md` (C6)
- `integration/tests/test_perf_equivalence.py` (C6)
- `reports/stage9/SOURCE_PROTEIN_DECISION.md` (C7)
- `reports/prespec_tapbp` (C7)
- `docs/THESIS_FRAME.md` (C8)
- `reports/PHASE_COMPLETION_SUMMARY.md` (C8)

## Preservation

All 6 protected files present and unmodified against HEAD.

## Environment

- interpreter running this check: 3.11.9 (`C:\Users\jwrup\Downloads\ERAP-vs-NMP-trial\.venv\Scripts\python.exe`)
- lockfile: DRIFTED
  - extra (2): pip, setuptools

## Tests

- state: PASSING
- collected: 84, failing: 0
- last run: 2026-12-30T01:02:58Z

## Report directories

| Directory | Files | Bytes |
| --- | ---: | ---: |
| `reports/integration` | 12 | 2,136,269 |
| `reports/paired_screen` | 1 | 23,649 |
| `reports/stage10_v2` | 22 | 18,541,297 |
| `reports/stage12_presentation_checkpoint` | 20 | 11,845,489 |
| `reports/stage8` | 12 | 913,696 |
| `reports/stage9` | 18 | 43,654,995 |
| `reports/step4_stratification` | 10 | 19,078,222 |

