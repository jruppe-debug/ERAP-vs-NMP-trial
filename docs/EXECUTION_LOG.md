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
