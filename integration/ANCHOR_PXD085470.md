# Preserve the PXD085470 paper analysis as the anchor

PXD085470 is the original mechanistic anchor, not just another row in the 34-accession screen. Its current analysis uses genotype/IFN/replicate arms and the paired independent-panel exact-permutation design documented in `reports/AACR_abstract_2027.md` and the original `ingest/` scripts.

Do not manufacture matched patient pairs by matching replicate labels across WT and KO arms. Unless the publication establishes a true matched biological design, the new paired McNemar workflow must refuse PXD085470. Re-run and preserve the existing scripts for the original ERAP1/TAP transport claim. Use new accessions to test external generalization, mechanistic boundaries and cross-pathway context.

The new pipeline's role is to ask whether independently observed treatment/perturbation-associated ligandome changes converge on prespecified pathways (ERAP trimming, TAP transport, peptide loading/editing, SUMO, NMD, IFN/JAK-STAT, stress/senescence and costimulation-associated modules), while retaining study-level heterogeneity and null findings.
