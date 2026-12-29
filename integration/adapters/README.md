# Adapter contract

Each dataset adapter must map the native search output and SDRF into the canonical TSV described in `integration/README.md`. Keep accession-specific parsers separate; never infer condition labels from filenames if SDRF/publication metadata disagree.

Required mapping decisions to document in an adapter's `README.md`:
- peptide sequence field and modification handling;
- sample/run-to-biological-replicate mapping;
- control/treatment mapping;
- matched pair definition (or explicit absence of pairing);
- source-gene mapping and ambiguity policy;
- abundance units and normalization, if quantitative;
- HLA assignment provenance and confidence;
- species and model.

`generic_tsv_adapter.py` is a column-renaming helper for tabular search results. It is intentionally not a parser for vendor raw files or a substitute for accession-specific SDRF review.
