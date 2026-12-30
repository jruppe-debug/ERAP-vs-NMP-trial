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

## C2 — Registry reconciliation (34 vs 37)

`python integration/registry/reconcile_registry.py` — builds
`data/manifests/CANONICAL_REGISTRY.tsv` (37 rows x 24 columns) and appends to
`data/manifests/REGISTRY_AUDIT.tsv`. Neither input is written: the 34-row
`accession_manifest.tsv` and the 37-row `stage6_accession_registry.tsv` stay as
they are, and two tests assert their bytes are unchanged after a run.

The union is 37. The three accessions in the Stage 6 discovery record but not in
the 34-row plan are `PXD038691`, `PXD056426`, `PXD085470`, each carried with
`membership=discovery_only`. No manifest accession is dropped. Note that
`reports/stage8/STAGE8_RUN_SUMMARY.json` names only PXD056426 and PXD085470 as
`anchor_ids_not_in_manifest`; PXD038691 is unaccounted for there. The registry
records all three rather than inheriting that omission.

**Availability and eligibility are separate fields.** `data_availability` is a
fact about files on this machine. `evidence_sufficiency` is a judgement about
whether a study design can answer the question asked of it; every non-default
value carries a written basis and the label `inferred`, never `verified`. Nine
accessions have a judgement so far; the other 28 are `undetermined` with
"Study design not yet read for this phase." as the basis. A BLOCKED accession is
blocked on a download, not scored as negative evidence —
`test_blocked_is_never_recorded_as_insufficient_evidence` enforces it.

Execution status uses the seven-state vocabulary, validated against a closed set
before write. Current distribution: BLOCKED 27, PARTIAL 7, COMPLETE 2,
VALIDATION_REQUIRED 1. Nothing is FAILED; nothing has run and failed.
Every BLOCKED row names the command that unblocks it.

Two derivation defects found and fixed while testing:

- `local_files()` looked only in `data/downloads/<ACCESSION>`. PXD085470 and
  PXD056426 predate that convention and sit under `cache/pxd085470/` and
  `cache/pxd056426_tbl/`, so both were reported as having no local data. Now
  both locations are searched.
- PXD060572 came out PARTIAL rather than VALIDATION_REQUIRED because the
  predicate keyed off membership in the Stage 7 differential table's `accession`
  column, which it is not in — its Stage 7 outputs are separate per-accession
  tables. Now keyed off those outputs. VALIDATION_REQUIRED is the right state:
  the tables exist, the sample-to-condition map does not, and that is neither a
  block nor a failure.

**Not a recovery — a false alarm, recorded because it was nearly written up as
one.** A `find` for `parse_directdia_pivots.py` returned nothing and I took the
script to be lost. It is tracked at HEAD as
`integration/ingest/parse_directdia_pivots.py` (committed in `434b67b`) and its
blob hashes to `c1f4864a…`, byte-identical to the copy in both
`AACR-Stage4.1-PXD066995-Pivot-Parser.zip` and
`AACR_Differential_Screen_Inputs.zip` (CRC `f69d6187` in each). Nothing was
restored over it: the add-only run on that archive reported 1 absent / 2
identical / 0 conflicts, and the one absent entry was the archive's own
`README_STAGE4_1.md`, which landed in `recovery/overlay_docs/`. The claim of a
lost file was briefly written into `recovery/UNRECOVERED.md` and removed once
`git cat-file` settled it. The lesson stands as a procedure note: a negative
`find` is not evidence that a tracked file is missing — `git ls-files` and
`git status` are.

Its 4 tests pass. Re-run against the deposited PXD066995 files the parser
reproduces the predecessor session's figures exactly: CV-50 11865 x 30
sha256 `82fb399d…`, CV-65 5359 x 30 sha256 `779f3ed8…`, both signatures
`TEXT_DELIMITED` (`50472e466173746146696c6573095047` = `PG.FastaFiles\tPG`), so
the `.xls` extension is wrong on both and an Excel reader cannot open them. The
two hashes independently match `recovery/ARCHIVE_INVENTORY.tsv`. Audit written to
`reports/integration/PXD066995_pivot_parse_audit.tsv`; the 17 MB of derived
tables under `data/processed/` are gitignored as regenerable.

**Preservation gap closed.** The C-1 snapshot did not cover the abstract or the
poster, which Phase 1 explicitly requires preserving. Four targets added
(`reports/AACR_abstract_2027.md`, `reports/AACR_poster_2027.pptx`,
`reports/stage8/MASTER_PROJECT_OUTLINE.md`,
`reports/stage12_presentation_checkpoint/INITIAL_RESEARCHER_SLIDE_OUTLINE.md`)
and the snapshot re-run. The overwrite audit now reports 2 CONFLICTs where C-1
reported 0; both are `.pytest_cache` entries that differ because tests have since
run. Rather than suppress them, each audit row now carries `path_class`, and the
summary separates `conflict_repository_content=0` from
`conflict_runtime_cache=2`. Zero scientific artifacts are in conflict.

**Provenance.** `docs/chat_history/README.md` records what the second ChatGPT
share link establishes: the build's original framing in the user's own words
(combination therapy, costimulation pathway, treatment-emergent pathology —
the same three contributions the thesis statement names, carried per accession in
the registry's `thesis_contribution`), the predecessor working directory that
explains the `"repository"` field in the committed stage summaries, and the
inherited lxml failure. Share pages render the user's turns and tool output only;
they are provenance references, not transcripts, and nothing is justified by
citing one alone.

Tests: 126 passed, 0 failed (108 after C1; +18 in
`integration/tests/test_registry_reconciliation.py`).

**Carried over from C0, committed here:** `uv.lock` and the `[tool.uv]
package = false` stanza in `pyproject.toml`, plus the rewrite of
`tools/status_ledger.py`'s drift check to read `uv.lock` across marker forks
(`requires-python` spans two minor versions, so numpy, scipy and contourpy each
resolve twice; a package counts as drifted only if the installed version matches
none of its forks). Written during C0 and left uncommitted.

## C3 — in progress: what the input survey found

Before writing the phase graph I extracted the real input paths of each stage
script rather than assuming them. Three inputs that stages 9-12 read are absent
from the working tree, and absent from all 12 recovery archives:

- `data/processed/PXD066995/sample_resolved/PXD066995_{minus50,minus65}_sample_resolved.tsv`
  and the matching `_sample_map.tsv` (read by `process_one_nmd_cv`,
  `jobs/stage9_mechanistic_integration.py:741`).
- `data/reference/detectable_source_protein_universe.tsv`
  (`jobs/stage10_step6_mechanistic_integration_v2.py:816`) — the measured
  source-protein universe the strict ORA depends on. `data/reference/` does not
  exist.
- `reports/stage10/pairing_overrides.tsv`
  (`jobs/stage10_step6_mechanistic_integration_v2.py:366`).

`git ls-files data/processed data/reference` returns nothing, so neither
directory has ever been committed. The committed Stage 9-12 output tables were
therefore produced from inputs that are not in this repository.

This widens the reproducibility problem the handoff describes. The known gap was
the lost Stage 8 generator; in fact Stage 9 onward cannot be re-run from the
committed tree either. The scripts exist, their inputs do not. Stage 7 is the
only part of the chain that has been shown to reproduce (C1).

What is present and does satisfy a declared input:
`data/downloads/PXD060572/Stratikos_30431_181224_report.pg_matrix.tsv` (2.8 MB),
read at `jobs/stage9_mechanistic_integration.py:443`, plus `KEY_30431.xlsx`.

The phase graph must therefore report stages 9-12 as BLOCKED on named missing
inputs, not as COMPLETE because their output tables happen to sit in `reports/`.
Output presence is not evidence of reproducibility. `reports/stage8/phase_status.tsv`
makes exactly that mistake today with its `some_artifact_present` rows.

The PXD066995 pivot parse (C2) produces
`data/processed/PXD066995/directdia_pivots/`, which is a different artifact from
the `sample_resolved/` tables Stage 9 wants. Whether the pivots can be resolved
to samples is the open question the chat log ends on, and it is C5 adapter work.

## Lean execution: the six scientific stages, end to end

Scope was cut to the six stages the goal names, built on the canonical schema
and nothing more. What runs:

| stage | module | output |
|---|---|---|
| 1 ingestion | `integration/adapters/spectronaut_pivot_adapter.py` | PXD066995 CV-50 / CV-65 canonical |
| 1 ingestion | `integration/adapters/diann_matrix_adapter.py` | PXD060572 sample map + protein long |
| 1 ingestion | `integration/adapters/peaks_adapter.py` | PXD061731 canonical + label conflicts |
| 2 differential | `integration/differential.py` | `reports/differential/*_differential.tsv` |
| 3 validation | `integration/power.py` | `reports/differential/POWER_FLOOR.tsv` |
| 4-5 integration | `integration/synthesis.py` | `reports/synthesis/*.tsv` |
| 6 figures | `integration/figures.py` | `reports/figures/FIG1_design_capacity.{png,pdf}` |

### The result that changes how the rest is read

A paired exact McNemar test on n units has a smallest attainable two-sided p
of `2 / 2**n`. **Six paired biological units are needed before p < 0.05 is
reachable at all.** The deepest axis in this repository carries four:

    PXD060572  trimming       n=4   floor 0.125
    PXD066995  NMD            n=3   floor 0.25
    PXD054491  trimming       n=2   floor 0.5
    PXD054494  trimming       n=2   floor 0.5
    PXD061731  IFN/chromatin  n=0   no within-unit pair exists

Every "0 peptides at q<0.05" in this project - the two PXD066995 contrasts
here and the four Stage 7 contrasts - is therefore a **power floor, not a
null result**. No effect size, however large, could have cleared the
threshold. Recording this as evidence of no effect would have been the
central error of the analysis.

`reports/synthesis/combination_hypotheses.tsv`: 3 two-axis pairings, **0
statistically supportable**, each limited by the weaker axis.

### Independent corroboration of the adapter

The Spectronaut adapter reaches **10,508 and 5,001 peptides** for CV-50 and
CV-65. `reports/stage9/STAGE9_RUN_SUMMARY.json`, written by the lost pipeline,
records 10508 and 5001. The two parse paths share no code, so the deposit is
being read the same way it was read before.

`KEY_30431.xlsx` resolves PXD060572: raw files 15476-15487 map to WT_1-4,
Compound_1-4 and ERAP1_KO_1-4, closing the handoff's
`sample_condition_mapping_required`. PXD061731's submission form decodes all
24 codes; **BKT-III and D13KT-III carry treated codes against "Untreated"
full names** and are written to `PXD061731_label_conflicts.tsv` and excluded,
not guessed at.

### What the schema refuses

`integration/schema.py` rejects, at write time: an identification carrying an
abundance; a zero standing in for a missing value; an abundance on a
`not_detected` or `not_measured` row; and a table whose biological units are
its MS runs. Eleven tests in `test_schema_prohibitions.py` hold these.

Tests: 142 passed, 0 failed.

### Not done

- C3 phase-graph runner, C4 Stage 8 reconstruction, C6 flame-graph pass.
  The stages here run as named modules; no graph layer was built over them.
- Stages 9-12 remain unreproducible for the reason recorded above: their
  inputs are absent from the tree and from all 12 archives.

## Registry correction: a sample sheet is not a measurement table

`availability_of()` classified any `.tsv/.csv/.txt/.xls/.xlsx` under an accession's
download directory as a quantitative table. PXD054097 holds exactly one local file,
`sample_info.xlsx`, so the committed `CANONICAL_REGISTRY.tsv` read
`data_availability = quant_table_local`, `execution_status = PARTIAL`,
`blocking_reason = "Quantitative table is local; no adapter has run on it."`
That reason was false: no quantitative table is local.

The repository's own Stage 6 walk already separated the two. For PXD054097,
`quant_or_identification_candidates` is empty and `sample_metadata_candidates` names
`sample_info.xlsx`, while `raw_or_sequence_files` lists 20
`*.csv.gz.pep.annotated.csv.gz` peptide tables and 8 FASTA files that were downloaded
on the predecessor machine. `find data/downloads/PXD054097 -type f | wc -l` returns 1:
those 20 tables are not in this clone.

`availability_of()` now takes the whole Stage 6 row and excludes files that row names
as sample metadata, and `execution_of()` gained a `metadata_local` branch. PXD054097
moves `quant_table_local -> metadata_local` and `PARTIAL -> BLOCKED`, with the unblock
command in its reason. Three audit rows were appended; no other accession changed.

Its `evidence_sufficiency` stays `undetermined`, which is the point of keeping the two
fields apart: the pSILAC design is documented and is not known to be unable to answer
the question. The files are simply not here.

Tests: `test_pathways.py` (6, new), two new cases in `test_registry_reconciliation.py`,
and one stale assertion there rewritten, since it asserted the behaviour just corrected.

Full suite: **156 passed, 0 failed, 36.2 s.**

### A correction to my own reading of the enrichment floor

Writing the pathway tests overturned a claim I had made. "A two-gene set cannot reach
q < 0.05 however it falls" is not true of the set size alone. With 4 of 20 genes
selected, a two-gene module landing fully inside gives a two-sided Fisher p of 6/190 =
0.032, which is callable. With 10 of 20 selected the same module gives 90/190 = 0.474,
because at that fraction the mirror table counts too. The floor is a joint property of
the module size and the selected fraction. `floor_p()` computed this correctly all
along; my description of it was wrong. The real PXD055207 main-effect families are
uncallable because most of the measured universe changed, not because the modules are
small.

## One entry point: integration/run_all.py

`python -m integration.run_all` runs the six scientific stages in order from
committed inputs. Eleven steps, 48 s end to end, all green:

    1 ingest        PXD066995 DirectDIA, PXD060572 DIA-NN, PXD061731 PEAKS,
                    PXD055207 Progenesis
    2 differential  PXD066995 CV-50 and CV-65, kept separate
    3 statistics    design capacity floor; PXD055207 2x2 factorial
    4 pathways      curated module over-representation
    5 synthesis     cross-axis evidence ledger
    6 figures       FIG1, FIG2

The first version of the runner reported the differential steps as BLOCKED.
They were not blocked. argparse exits 2 on a missing argument, the runner
read exit 2 as BLOCKED, and I had given the step no arguments at all. A
runner defect was therefore printed as a data gap -- the exact collapse the
contract forbids, in the direction that makes a bug look like a scientific
limit. The runner now requires the word BLOCKED in the step's own output
before it will call a step blocked, and `integration/tests/test_run_all.py`
holds that distinction: a usage error must exit 2 *without* saying BLOCKED,
a missing input must exit 2 *with* it.

A second defect the same run exposed: the differential arguments pointed at
`data/processed/PXD066995/PXD066995_*_canonical.tsv`, while the adapter
writes to a `canonical/` subdirectory. A test now asserts the runner's paths
are files the adapters actually produce, so the two cannot drift again.

Full suite: 160 passed, 0 failed, 40.3 s.

## PXD054417: an IFN-gamma arm, and the depth artifact in it

The DIA-NN precursor report is now adapted. 18 acquisitions collapse to 3 paired
units, because the three input amounts are a loading titration of one cell line
and the replicate column in the SDRF carries a bare integer with no documented
type. Three units is the ceiling this deposit can support; the exact-McNemar
floor at n=3 is 0.25, so nothing in it can reach q<0.05.

The differential finds 6899 gained against 353 lost peptides. That is not an
IFN-gamma result. The treated arm is sampled 2.3x deeper than the control arm
(6209 against 2651 peptides per sample), and a detection contrast counts
peptides, so the deeper arm gains them for that reason alone. The ledger now
computes this ratio for every differential axis and carries it as the axis
limit. It fires on PXD054417 and stays silent on PXD066995, whose two arms are
sampled to within 0.1% of each other.
