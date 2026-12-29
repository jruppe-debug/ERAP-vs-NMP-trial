<!-- Snapshot of ~/.claude/reference/paired-omics/WORKFLOW.md as of this commit.
That global path is the copy the screening agent runs; this one exists so the
prespecification in PRESPEC_TAPBP_2026-12-27.md can be read against the exact
runbook text that was in force. Edit the global copy, then re-snapshot here. -->

# Paired within-patient proteomics / immunopeptidomics — portable workflow

Global reference. Applies to any public proteomics deposition where the same
individual appears under two or more conditions: treatment arms, timepoints,
diagnosis→relapse, tumour→normal, pre→post.

Worked example that produced it: PXD068731 (AML, untreated vs *ex vivo*
cytarabine, 6 patients). Dataset-specific detail lives in
`~/aml-sandbox/docs/PXD068731-paired-immunopeptidome-spec.md`.

Companion script: `screen_paired.py` in this directory.

Evidence labels: **[V]** verified by a command run against the live API or a
local file; **[I]** inferred; **[U]** unverified.

---

## 1. The whole network surface

Four endpoints and one MCP. Nothing else is needed to go from "a PMID" to "a
within-patient peptide contrast".

| # | Call | Gives | Verified |
| --- | --- | --- | --- |
| 1 | PubMed MCP `get_article_metadata(PMID)` | DOI, PMC id, journal | **[V]** |
| 2 | `GET https://www.ebi.ac.uk/europepmc/webservices/rest/{PMCID}/fullTextXML` | Methods: engine, FDR, length window, binder filter | **[V]** |
| 3 | `GET https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{ACC}` | title, organisms, diseases, keywords, instruments, references, `submissionType` | **[V]** |
| 4 | `GET https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{ACC}/files?pageSize=100&page=N` | per file: `fileName`, `fileSizeBytes`, `fileCategory.value`, `publicFileLocations` | **[V]** |
| 5 | `GET https://www.ebi.ac.uk/pride/ws/archive/v3/search/projects?keyword=…` | archive-wide discovery, flat JSON array | **[V]** |
| 6 | `GET https://ftp.pride.ebi.ac.uk/pride/data/archive/{YYYY}/{MM}/{ACC}/{file}` | the SDRF and the search-result tables | **[V]** |

Non-PRIDE repositories, same role, different base: MassIVE
`https://massive.ucsd.edu/ProteoSAFe/proxi/v0.1`, ProteomeCentral
`https://proteomecentral.proteomexchange.org/api/proxi/v0.1`. Both speak PROXI,
so the project/file split is the same shape. **[V]** that the URLs are in use
here; **[U]** that the field names match PRIDE's.

One-time, reused by every dataset forever: HLA Ligand Atlas release 2020.12
from hla-ligand-atlas.org — `HLA_peptides.tsv`, 4.5 MB, 223,247 rows, CC-BY
4.0. **[V]**

### API traps, each one already paid for

- **v2 returns HTTP 200 with an empty body.** Use v3 only. **[V]**
- **v3 has returned HTTP 500** (observed 2026-12-01). Retry with backoff; never
  write a partial manifest, because downstream array sizes come from its row
  count. **[V]**
- **`checksum` is empty** on PXD068731 files, so PRIDE publishes no checksum to
  verify against. For a zip, `zipfile.testzip()` is the only integrity check.
  **[V]**
- **Never resume a PRIDE download with `curl -C -`.** It yields a byte-exact
  but truncated deflate stream that passes a size check and fails `testzip()`.
  **[V]**
- **`fileSizeBytes` can exceed `Content-Length`.** Trust neither alone. **[V]**
- **The archive path contains a `YYYY/MM` you cannot derive** from the
  accession. Take the URL from `publicFileLocations`, never construct it. **[V]**
- `publicFileLocations` gives `ftp://`; rewrite the scheme to `https://` and
  the same host serves it. **[V]**

---

## 2. The gate — run before downloading anything

Five checks, all from calls #3 and #4 plus one small SDRF. `screen_paired.py`
automates all five.

1. **Does the deposition publish search results, or only raw?**
   `fileCategory.value == "SEARCH"` on at least one file. If not, the workflow
   stops being compute-light: you need a search engine and a FASTA. Locally
   measured ceilings: Comet runs a pruned DB in 6 GB, Sage needs 30–42 GB.
   **[V]**
2. **Is there an SDRF?** `fileName` matching `\.sdrf\.(tsv|csv)$`. Without one
   the pairing is an inference from filenames, not a fact.
3. **Does `characteristics[individual]` repeat, with a second characteristic
   varying inside the repeat?** That repetition *is* the paired design. No
   repeat, no workflow.
4. **Is `characteristics[mhc typing]` populated?** If `not available`, you
   cannot reproduce the paper's binder filter and your peptide set is
   pre-filter. Say so; do not silently skip the step.
5. **Count wells and surviving peptides per arm per patient.** Unequal depth
   gives a set difference a direction before biology touches it.

### Keep the axes apart

A column varying within an individual is a candidate axis, not a design. Three
axes, never lumped — lumping them once flagged six tumour-vs-normal depositions
as timepoint candidates. **[V]**

- **timepoint**: relapse, diagnosis, remission, refractory, pre/post, baseline,
  T0/T1, follow-up
- **treatment_arm**: untreated, control, vehicle, DMSO, mock, IFN, a drug name
- **tissue**: malignant/benign, tumour/adjacent/normal, metastasis

A column can also vary for a boring reason — replicate, fraction, instrument,
charge, acquisition setting. Those are filtered by name.

---

## 3. The processing core

Compute-light path. Inputs are search-result tables, never raw.

```
per run file:  strip non-alpha, uppercase, keep the paper's length window
per sample:    union over that sample's runs
per sample:    drop peptides present in the benign atlas (exact sequence)
per individual: A−B, B−A, A∩B
```

Three nested loops over a few thousand strings. Milliseconds.

Minimum schemas to read:

```
SDRF            comment[data file]              → run/well id
                characteristics[individual]     → individual
                characteristics[treatment|time] → arm
                characteristics[mhc typing]     → gate 4
PEAKS peptide   column "Peptide"      (other engines name it differently)
atlas TSV       column "peptide_sequence"
```

### Report all three cells, not one

A one-sided export (`A−B` alone) hides the denominator and hides the reciprocal.
Emit `A−B`, `B−A` and `A∩B`. On PXD068731 the one-sided export read 2103
gained; the full 2×2 read 2103 gained against 1259 lost, and dropping two
failing wells flipped it to 1044 against 1335. **[V]** The direction of the
headline finding was an artefact of reporting one cell.

### Composition QC, one pass over strings you already have

Per run file, compute the fraction of peptides ending in K or R, and the 9-mer
fraction. A class I ligandome sits at 6–15% K/R. Above 0.25 K/R with a
suppressed 9-mer fraction, and no A3-supertype allele in the genotype to
explain it, the run is tryptic contamination, not a ligandome. **[V]**
Reference implementation: `~/Desktop/pmhc-pipeline/scripts/analysis/well_qc.py`.

Wire it into the build. A QC script nobody calls is not a gate — on PXD068731
the two failing runs reached the delivered signature and carried half of it.
**[V]**

### What this core cannot do

Presence/absence has no depth guard: a peptide absent from one arm may be gone
or merely unsampled, and the two are indistinguishable. The heavy fix is
rarefaction over PSM tables (rarefy to a fixed integer PSM count, repeat the
draw, require a detection frequency — see `~/PXD038691/step3.py:31,72`, which
uses 200 draws at a 0.7 detection threshold). **[V]** The light fix is to
report all three cells and the per-arm depth, so a reader can judge it.

---

## 4. Reporting rules

- Quote thresholds as the values actually used, with `file:line` **and** the
  CLI flag. A default and a run-time override are different numbers: PXD038691
  recorded `rarefy_target_psm = 6000`, but `--rarefy-to` defaults to
  `pair-min`. **[V]**
- Name the predictor per class. NetMHCpan-4.2 is class I; class II is
  NetMHCIIpan-4.3. **[V]**
- Carry an `hla_class` column only where it is measured. A class label derived
  from an atlas lookup exists only for peptides *in* the atlas, so it cannot
  stratify the peptides the atlas filter removed. **[V]**
- Absence from the benign atlas is absence of evidence of benign presentation,
  not tumour specificity.
- If the paper's binder filter cannot be reproduced because typing was not
  deposited, say the set is pre-filter rather than presenting it as the
  paper's.

---

## 5. Citations

- **Marcu A, et al.** HLA Ligand Atlas: a benign reference of HLA-presented
  peptides to improve T-cell-based cancer immunotherapy. *J Immunother Cancer*
  2021;9:e002071. PMID 33858848.
  doi:[10.1136/jitc-2020-002071](https://doi.org/10.1136/jitc-2020-002071) **[V]**
- **Gilioli D, et al.** Therapy induced senescence promotes immunogenicity in
  acute myeloid leukemia through reduced EZH2 activity. *Nat Commun*
  2026;17(1). PMID 42697881.
  doi:[10.1038/s41467-026-76853-1](https://doi.org/10.1038/s41467-026-76853-1)
  — PXD068731. **[V]**
- **Nelde A, et al.** Immune Surveillance of Acute Myeloid Leukemia Is Mediated
  by HLA-Presented Antigens on Leukemia Progenitor Cells. *Blood Cancer Discov*
  2023;4(6):468–489. PMID 37847741.
  doi:[10.1158/2643-3230.BCD-23-0020](https://doi.org/10.1158/2643-3230.BCD-23-0020)
  — PXD038691, paired diagnosis→relapse. **[V]**

Article metadata from PubMed; DOI links reproduced as that source requires.
