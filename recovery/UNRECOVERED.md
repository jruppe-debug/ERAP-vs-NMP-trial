# What the recovery did not recover

Checkpoint C1, 2026-12-29. Everything here was searched for and is not present.
Recording it is the point: a missing generator that nobody writes down becomes,
a few months later, a result nobody can defend.

## The Stage 8 generator script

**Status: gone. Not recoverable from anything in this repository.**

Evidence:

- No `stage8*.py` is tracked (`git ls-files | grep -i stage8` returns only the
  `reports/stage8/` output tables and markdown).
- No archive entry under `recovery/source_zips/` has `stage8` anywhere in its
  path. Checked against `recovery/ARCHIVE_INVENTORY.tsv`, which lists all 480
  entries of all 12 archives with sizes, CRC32 and SHA256.
- The 29 Python files that do exist across those archives are listed in the
  same inventory; none of them writes a `reports/stage8/` table.

What survives is the output: eleven files under `reports/stage8/`, including
`master_accession_registry.tsv`, `peptide_change_decomposition.tsv`,
`mechanistic_priority_queue.tsv`, `common_peptide_schema_contract.tsv` and
`ERAP1_source_bridge_coverage.tsv`.

Consequence for C4: those tables are **reference artifacts, not targets**. The
reconstruction derives what the documented rules support and stops there. A
column that cannot be derived from a stated rule stays listed as unresolved in
`reports/stage8/IRREPRODUCIBLE_COLUMNS.md`. Inventing a derivation because it
happens to reproduce a historical number would convert an unknown into a
fabricated method, and the number would then look validated when it is not.

## `reports/stage8/phase_status.tsv` pointed at files that did not exist

Not a loss, but a defect worth recording next to one. Four of its nine rows
carried `some_artifact_present` while naming `reports/stage7/...` paths that
were absent from the working tree until this checkpoint restored them. Artifact
presence was being asserted, not checked. C3 replaces that table with one
derived from file existence and gate results.

## Not missing, previously assumed missing

- **Stage 7 code and all 21 outputs.** Restored in C1 from
  `AACR-Stage7-Integration-Overlay-2026-12-29.zip`; 30 of 30 entries were absent
  from disk, so nothing was overwritten, and the re-run reproduces all 18
  generated tables (`reports/stage7/STAGE7_REPRODUCTION_2026-12-29.json`).
- **The 34-vs-37 reconciliation table.** It was inside the same archive and is
  now at `reports/stage7/34_vs_37_accession_reconciliation.tsv`. C2 still builds
  the canonical registry: that table records a status, not an eligibility
  judgement, and it does not separate "we have no data" from "the design cannot
  answer the question".

