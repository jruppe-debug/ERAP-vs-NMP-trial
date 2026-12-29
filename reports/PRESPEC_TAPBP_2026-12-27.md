# Prespecification: TAPBP as the second editing axis

Written 2026-12-27, before the 120-accession PRIDE screen returned its
shortlist. That ordering is the only thing that makes what follows a test, so
this file states the hypothesis, the statistic, the predictions and the decision
rule, and nothing else. The operational copy the screening agent runs from is
`~/.claude/reference/paired-omics/AGENT_WORKFLOW.md` Step 5; if the two ever
disagree, this file is the record of what was committed to in advance and the
runbook is wrong.

## Hypothesis

Peptide *editing* failure, not peptide *transport* failure, is the lesion that
reshapes a within-patient repertoire. ERAP1 trims the N-terminus before loading;
tapasin (TAPBP) proofreads and exchanges peptides in the loading complex. Both
edit. TAP1 and TAP2 only transport. The two editors should behave alike and
unlike the transporters.

## Why TAPBP, and not any other candidate

Two independent lines, different data and different assays:

- `ingest/test_pathway_termini.py` on PXD056426: TAPBP ranks 3rd of 10 lesions
  at d = +0.0660, immediately behind ERAP1 at +0.0759, and far above the rest of
  its own loading complex (CANX +0.0088, CALR +0.0061). The two TAP arms are the
  only negatives.
- `reports/AACR_abstract_2027.md`: across 41 evaluable diagnosis/relapse pairs
  in GSE327386, TAPBP is the single antigen-processing gene whose change
  survives adjustment for blast purity (intercept -0.268, p = 0.0005). HLA-A/B/C
  and B2M do not; they track purity at r = 0.42-0.61.

Neither is a test. The termini rank was read off a ranking, so its nominal
one-sided p (ERAP1 and TAPBP at ranks 1 and 3 of 10, p = 2/45 = 0.0444) is
hypothesis generation. The AML result is a transcript measurement and says
nothing about peptides. Neither panel in hand can replicate the other, because
PXD085470 has no TAPBP arm. That gap is why this file exists.

## Statistic

For arms A (baseline) and B (perturbed or relapse), on benign-excluded 8-12mers:

    d = TVD(P1 distribution, B vs A) - TVD(POmega distribution, B vs A)

Every replicate subsampled without replacement to the shallowest replicate in
that accession, 200 draws, RNG seeded per replicate from its own name, mean
reported. Depth equalisation is load-bearing, not hygiene: TVD is nonlinear, so
a shallow arm looks divergent for being shallow. Including the assembly-null
B2M arm drops the common depth to 155 peptides and reorders the entire table;
at 2,323 it is stable. B2M is excluded here for the same reason it is excluded
in `ingest/pool_erap_rank.py` -- it abolishes class I assembly, so its peptides
are not a repertoire.

## Predictions

All three required. Each can sink the hypothesis alone.

1. **Sign.** d > 0 wherever an editing step is lost or reduced; d <= 0 wherever
   transport is the lesion. A TAP-axis perturbation giving d > 0 as large as an
   editing one falsifies the split.
2. **Magnitude ordering.** |d| for an editing lesion exceeds |d| for any
   loading-complex member that is not TAPBP. If TAPBP's lead over CALR and CANX
   does not reproduce, TAPBP is loading complex after all and the grouping was
   pareidolia.
3. **Independence from richness.** d must not be predictable from arm peptide
   count. Fit d on log richness across all arms of an accession; the editing arms
   must still separate on the residual. This is the control that killed the naive
   CPM readout on GSE324153, and it is the prediction most likely to kill this.

## Decision rule, fixed in advance

Across the N accessions carrying an editing-axis or relapse contrast, count how
many satisfy all three predictions. Exact binomial against p = 0.5, one-sided.
Report the count whatever it is. Three of three is p = 0.125 and is NOT
significant; it must not be written up as a trend.

## What this cannot establish

A relapse pair is not a TAPBP knockout. If d > 0 at relapse, that is consistent
with editing loss and equally consistent with anything else that lengthens
N-termini. The knockout panels establish what the statistic means; paired patient
data can only show whether the same shape appears. Causal language about TAPBP
requires a TAPBP arm in a knockout panel, and neither panel currently held has
one.
