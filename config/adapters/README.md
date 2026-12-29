# Accession adapter configuration

The schema-driven normalizer requires a reviewed JSON mapping from canonical fields to exact source headers. Do not guess column names from study titles or filenames.

Example mapping (DIA-NN; confirm exact headers in the profile TSV first):

```json
{
  "peptide_sequence": "Stripped.Sequence",
  "modified_sequence": "Modified.Sequence",
  "source_protein": "Protein.Ids",
  "run_id": "Run",
  "abundance": "Precursor.Quantity",
  "q_value": "Q.Value"
}
```

Use an explicitly curated sample-map file to add cell line, treatment, biological unit, technical replicate, timepoint, genotype, resistance status, HLA and other design factors. The normalizer never infers those values from filenames.

## Required accession-specific handling

- PXD054097: preserve pSILAC channel/intensity fields, cell line, drug, treatment/control pool, resistance state and T1/T2. T1/T2 are not assumed to be biological replicates.
- PXD054417: preserve DIA-NN Run, precursor/stripped peptide, q-value, quantity, input-cell number, cytokine, timepoint and replicate.
- PXD054491/494: keep Part I/II provenance and the common Stratikos publication-family identifier; do not count the two accessions as independent studies.
- PXD055207: retain 2x2 hypoxia x BafA1 factors; do not infer a factorial interaction from a non-quantitative peptide list.
- PXD060572: whole-proteome only. Never pass it through the pMHC peptide normalizer; process as orthogonal protein-abundance evidence.
- PXD061731: join PEAKS peptide/PSM/protein records to sample/run IDs from SDRF and submission form; preserve model and genotype.
- PXD066995: keep CV -50 and CV -65 separate; keep targeted PRM as a validation layer, never as discovery replicates.

`sequence_valid` is a data-quality flag. Invalid/modification-containing strings are preserved in `source_row_json`; they are not silently rewritten into clean peptide sequences.
