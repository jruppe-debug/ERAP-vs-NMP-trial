# Build status

Derived from the working tree and git history by `tools/status_ledger.py`. Every value here is measured, not asserted. Regenerate before trusting it; where this disagrees with `docs/EXECUTION_LOG.md`, this file is correct.

Generated: 2026-12-30T03:03:10Z

## Git

- branch: `handoff-2026-12-29` at `7c2edfc9` — Separate sample metadata from measurement tables in the registry; test the pathway floor
- upstream `origin/handoff-2026-12-29`: pushed: yes
- `main` at `434b67bd`, `origin/main` at `434b67bd`: unchanged, as required
- working tree: 6 uncommitted entr(y/ies)
  - `M docs/EXECUTION_LOG.md`
  - ` M integration/pathways.py`
  - ` M reports/figures/FIG1_design_capacity.pdf`
  - ` M reports/figures/FIG2_hypoxia_x_autophagy.pdf`
  - `?? integration/run_all.py`
  - `?? integration/tests/test_run_all.py`

## Checkpoints

| Checkpoint | Status | Commit | Artifacts present |
| --- | --- | --- | --- |
| C-1 | COMPLETE | `97f8093` | 4/4 |
| C0 | COMPLETE | `4f317ab` | 4/4 |
| C1 | COMPLETE | `a08c6ba` | 6/6 |
| C2 | PARTIAL | `d820f43` | 3/4 |
| C3 | PARTIAL | `c0b97f7` | 0/3 |
| C4 | NOT_STARTED | `—` | 0/2 |
| C5 | NOT_STARTED | `—` | 0/4 |
| C6 | NOT_STARTED | `—` | 0/3 |
| C7 | NOT_STARTED | `—` | 0/2 |
| C8 | NOT_STARTED | `—` | 0/2 |

`UNCOMMITTED` means every declared artifact exists but no checkpoint commit carries it. `PARTIAL` means a checkpoint commit exists but artifacts it declared are missing — that is a claim the filesystem does not support.

### Declared but absent

- `data/manifests/fetch_log.tsv` (C2)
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
- lockfile: MATCHES_LOCKFILE

## Tests

- state: FAILING
- collected: 163, failing: 3
- last run: 2026-12-30T03:02:57Z
  - `integration/tests/test_pathways.py::test_a_two_gene_module_is_not_callable`
  - `integration/tests/test_registry_reconciliation.py::test_an_accession_can_be_available_and_undetermined`
  - `integration/tests/test_registry_reconciliation.py::test_an_accession_can_be_eligible_with_no_local_quantitative_table`

## Report directories

| Directory | Files | Bytes |
| --- | ---: | ---: |
| `reports/differential` | 5 | 777,609 |
| `reports/factorial` | 1 | 946,062 |
| `reports/figures` | 4 | 502,147 |
| `reports/integration` | 13 | 2,139,909 |
| `reports/paired_screen` | 1 | 23,649 |
| `reports/pathways` | 1 | 4,444 |
| `reports/stage10_v2` | 22 | 18,541,297 |
| `reports/stage12_presentation_checkpoint` | 20 | 11,845,489 |
| `reports/stage7` | 22 | 6,846,405 |
| `reports/stage8` | 12 | 913,696 |
| `reports/stage9` | 18 | 43,654,995 |
| `reports/step4_stratification` | 10 | 19,078,222 |
| `reports/synthesis` | 2 | 3,204 |

