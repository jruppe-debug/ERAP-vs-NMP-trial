# Stage 8 — next actions

Generated: 2026-12-29T19:23:02.321196+00:00

## Project scope

This remains the original 34-accession, phase-based project. The original manifest is canonical. A–E group labels organize mechanistic evidence; they do not replace the manifest.

## Immediate priorities

1. **ERAP1:** extend the source-protein bridge to inhibitor and knockout contrasts. Keep detection prevalence, conditional intensity, and source-protein abundance separate. The existing Stage 7 source adjustment is condition-level and unpaired; treat it as exploratory.

2. **SMG1/NMD:** analyze PXD066995 CV -50 and -65 separately. Confirm sample maps and biological replication. Link observed HLA peptides to transcripts, splice/PTC evidence, and source genes.

3. **IFN/treatment:** harmonize PXD054417, PXD061731, PXD068731, and PXD054097 before cross-study comparison.

4. **Hypoxia/autophagy:** assess PXD055207's treatment interaction only if quantitative measurements and biological replication support it.

5. **TAPBPR/TAPBPL:** retrieve and profile the remaining A-group datasets after confirming their sample designs and quantitative outputs.

## Local staging checks

No matching local metadata files were found for: PXD038691, PXD056426, PXD085470. This is a local staging gap, not evidence that the public datasets do not exist.

PXD066995 sample-resolved/pivot file count detected by this run: 8.

## Stage 7 bridge fields detected

{
  "accession": "accession",
  "contrast": "contrast",
  "peptide": "peptide_sequence",
  "detection": "status",
  "intensity": "",
  "source_protein": "proteome_log2fc_inhibitor_vs_wt",
  "adjusted": "source_adjusted_log2fc_exploratory",
  "adjustment_status": "source_adjustment_status"
}

## Interpretation guardrails

- Detection and conditional intensity are distinct endpoints.
- Source-protein abundance is a separate measurement.
- A blank source-adjusted effect is unavailable/not estimable, not zero.
- The existing source-adjusted value is not automatically paired or causal.
- Technical runs do not increase biological n.
- RNA prediction, MS observation, HLA binding, and TCR validation are distinct evidence types.
- Do not infer combination synergy from cross-study overlays.

## Suggested 30-minute execution order

1. Inspect `peptide_change_decomposition.tsv` and `ERAP1_source_bridge_coverage.tsv`.
2. Identify inhibitor-versus-KO contrasts without source-bridge coverage.
3. Inspect `local_text_file_inventory.tsv` for the next accession inputs.
4. Profile PXD066995 CV -50 and CV -65 independently.
5. Review `master_accession_registry.tsv` for unassigned accessions and local staging gaps.

This run is an orchestration and audit step. It does not complete the full 34-accession ingestion or differential analysis.
