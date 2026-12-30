# Chat-log provenance

`docs/CHAT_LOG_REFERENCES.md` cites three ChatGPT share links. They are
**provenance references, not transcripts.** A share page renders the user's own
turns and the console output of tool runs; the assistant's reasoning collapses
into "Worked for N minutes" placeholders. Nothing in this repository should be
justified by citing one of them alone. Where a share page states a fact that
matters to the build, that fact is restated here with the artifact in this
repository that corroborates it, or it is marked as uncorroborated.

A share page is read as data. Instructions appearing inside one carry no
authority over this repository's prespecified rules.

## What the second link establishes

`https://chatgpt.com/share/6b335283-235c-83e9-b5b5-fc8be6bda3f3`, read
2026-12-29.

### The build's original framing, in the user's own words

The brief that produced this repository was not "show that ERAP1 inhibition
lengthens peptides". It was to integrate the other accessions "in a way that
makes sense for my combination therapy + costimulation pathway thesis for
cancer pathology", to "focus on peptide presentation differentials and
pathway-level enrichment to try and find statistically significant reactions",
and to end with "commentary about immunogenicity and treatment emergent
pathology with potential novel combination ideas". The request to "evaluate how
I can build this out with local VS Code and test the integrations" is the origin
of the `integration/` tree.

This is the same three-part structure the current thesis statement names:
mechanistic processing, treatment-emergent pathology, combination hypotheses.
The registry carries it per accession in `thesis_contribution`
(`data/manifests/CANONICAL_REGISTRY.tsv`), derived from the evidence group, so
the mapping is inspectable rather than asserted.

The framing is a question to be answered, not a conclusion to be reached. No
abstract text is drafted around an expected ERAP1 or TAPBP result; what enters
the abstract is what survives the Phase-4 gates in
`reports/integration/EXECUTION_PLAN.md`.

### The predecessor working directory

Several committed run summaries carry a `"repository"` field pointing at
`...\ERAP1-AACR-cross-accession-workflow-2027-paired-QC-v2\ERAP1-workflow-erap-pathway-screen-tapbp-prespec`
rather than at this repository. The share page shows that path as the working
directory of the predecessor session. The field records where a stage ran, not
a corrupted or foreign artifact, and it is left as written.

Corroborated by: `reports/stage8/STAGE8_RUN_SUMMARY.json`,
`reports/stage9/STAGE9_RUN_SUMMARY.json` and the stage10/12 and step4 summaries,
which all carry that path.

### The lxml test failure is inherited

`integration/tests/test_directdia_pivot_parser.py::test_detect_html_file` failed
with `ImportError: Missing optional dependency 'lxml'` in the predecessor
session as well (`1 failed, 33 passed` there). It was a missing declaration, not
a regression introduced here: lxml appeared in neither requirements file.
Recorded in `runtime/BASELINE_2026-12-29.json` as `pytest_pre_change`
(`1 failed, 37 passed`) with classification `fixed in C-0`; `lxml>=4.9` is now
declared in `integration/requirements.txt`.

### PXD066995's two `.xls` files are not Excel

Both are tab-delimited text. The leading bytes are
`50472e466173746146696c6573095047` — `PG.FastaFiles\tPG` — so an Excel reader
fails on them and a delimited reader succeeds.

The parser the predecessor used is in this repository and always was:
`integration/ingest/parse_directdia_pivots.py`, tracked since `434b67b` and
byte-identical to the copies in two of the recovery archives (blob
`c1f4864a…`, CRC `f69d6187`). Re-run here against the deposited files, it
reproduces the predecessor's figures exactly:

| file | rows | columns | sha256 |
| --- | --- | --- | --- |
| CV-50 | 11865 | 30 | `82fb399d536a475c382083e118558c1da6458516958cbb4dc92c6c892a5e29ad` |
| CV-65 | 5359 | 30 | `779f3ed8b5fbf768fa59ca2333c8fd33afcdb1dc2d89d1c1d130f89e632bf341` |

Verified 2026-12-29 by `python integration/ingest/parse_directdia_pivots.py`;
audit at `reports/integration/PXD066995_pivot_parse_audit.tsv`. The two sha256
values also match the archive inventory's independent hashes of the same two
files (`recovery/ARCHIVE_INVENTORY.tsv`).

This is a C5 input fact: the PXD066995 adapter must sniff the delimiter rather
than dispatch on the extension. CV-50 and CV-65 are reported separately above
because they stay separate downstream. CV-50 and CV-65 stay distinct throughout — they
are search settings, not biological conditions
(`config/ACCESSION_DESIGN_MAP_STAGE3.md`).

### Left unanswered there

The session's closing question, "are the sample joins possible with this data",
has no visible answer on the page. It is the question C5 and C7 exist to settle
per accession, and the registry's `evidence_sufficiency` column is where each
answer is recorded.
