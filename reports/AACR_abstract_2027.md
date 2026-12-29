# AACR Undergraduate Student Caucus — abstract draft
Joseph Ruppe, University of Notre Dame. Abstract deadline 2027-03-02.

**Title.** A two-axis immunopeptidome readout separates antigen transport defects
from antigen trimming defects

**Background.** Cytotoxic T cells read a tumour through short peptides displayed on
MHC class I. Two classes of lesion in the antigen-processing machinery hide a tumour
and look alike in the usual measurement: loss of the TAP transporter, which admits
peptides to the endoplasmic reticulum, and loss of ERAP1, the aminopeptidase that
trims them. Telling them apart is now a drug-development question, because ERAP
inhibitors have entered Phase 1/2 (GRWD5769, NCT06923761) while TAP loss is not
addressable the same way. Immunopeptidomics reports peptide counts, and counts fall
under either lesion.

**Methods.** Two independently generated published knockout immunopeptidomes were
reanalysed together: PXD085470 (HAP1 +/- IFN-gamma, timsTOF Pro2, PEAKS 11) and
PXD056426 (HAP1, Q Exactive HF, DIA-NN), 16 knockout arms in total. Each arm carries
two numbers: repertoire richness, rarefied by a closed-form expectation (no
resampling, no seed) to its own pairwise depth floor against its wild type, and mean
peptide length. Length is scored against the non-lesion arms of its own panel, so two
instruments and two search engines never share a scale. All 16 arms rank on one list
and are tested by exact permutation over arm labels, the arm being the unit of
exchangeability. MHCflurry 2.5.45 predicted binding. A paired primary AML cohort
(GSE327386, 41 evaluable diagnosis/relapse pairs) was regressed on a lymphoid-purity
score and the intercept tested.

**Results.** The three trimming arms take ranks 1, 2 and 3 of 16 (exact p = 1/560 =
0.0018). Either dataset alone reaches only p = 0.100, so replication across
independent panels, not sample size, produces the result. The ranking is not an
artifact of the model: it survives all 13 leave-one-training-arm-out refits (worst
p = 0.0022) and is unchanged with the richness slope set to zero, so what carries it
is per-panel centring rather than a fitted correction. Within PXD085470, ERAP1 loss
is the only lesion that preserves a wild-type repertoire (0.995, 95% CI 0.894-1.096)
while gaining length (+0.570 residues, interval disjoint from wild type); TAP2 loss
moves both axes and TAP1 loss moves only richness. Sequencing depth cannot generate
this: rarefying wild type to each knockout's own depth shortens it by 0.03-0.04
residues, the opposite sign. Mechanistically, per-replicate N-terminal minus
C-terminal composition divergence separates ERAP from TAP arms 18 of 18 by sign,
matching ERAP1's N-terminal and TAP's C-terminal specificity. Finally, the peptides
ERAP1 loss adds remain usable: the 11-residue-and-longer space expands 2.6-fold
(2,222 to 5,787 peptides) with the predicted-binder rate essentially unchanged
(0.847 vs 0.876 in wild type), whereas long peptides under TAP loss bind at only
0.376-0.455. In absolute terms the long ERAP1-loss peptides have a median predicted
affinity of 60 nM against 41 nM in wild type, while the long peptides left by TAP1
and TAP2 loss sit at 1,802 and 3,321 nM - 30-55-fold weaker and immunologically
implausible. They are also largely new sequence: 82% of the long peptides ERAP1 loss
adds contain no 8-10mer the wild type presents, and those novel-core peptides bind at
78 nM (81.5% within a 2% rank), against 5,852-6,292 nM and 32-33% for the same class
under TAP loss. The overlap fraction itself is a background rate, identical across all
three lesions. The cost of predicting rather than eluting is quantifiable: a standard
2%-rank filter discards 11.7% of eluted 11-12mers under ERAP1 loss but 55.7% under TAP2
loss, and would throw away 755 of the 4,137 genuine ligands ERAP1 loss adds.
In primary AML, HLA-A/B/C and B2M changes track blast purity
(r = 0.42-0.61) and do not survive adjustment, while TAPBP does (intercept -0.268,
p = 0.0005) and ERAP1 is purity-independent (r = 0.030).

**Conclusions.** Repertoire size reports that antigen display is broken; peptide
length, read conditional on that size loss, reports where. The pair separates
trimming from transport lesions across two independent knockout panels, and the
trimming lesion enlarges the long-peptide space without degrading predicted binder
quality - the assumption an ERAP-inhibitor pharmacodynamic readout rests on. The
readout requires correct HLA typing, which the eluted ligandome itself supplies
(4.5-7.7x binder-rate discrimination against mistyped panels). Limitations: every
available transport and trimming knockout is on the HAP1 background; the design's
exact-permutation floor is 0.0667 per panel, so significance comes from pooling; and
binding is predicted, not measured.

## Deviations and open items
- Earlier framing called the two readouts "orthogonal". They are not: in raw data they
  are strongly coupled, which is why length must be read conditional on richness.
- MHCflurry binder rates are allele-conditional. On deliberately mistyped panels the
  whole structure collapses (WT 11+mer rate 0.876 -> 0.114 / 0.196), which is both the
  caveat and the evidence that the correct panel is identifiable.
- A predicted hypothesis was refuted by its own test. MHCflurry's processing model, which
  is trained on ERAP-intact eluted ligands, was expected to misjudge ERAP-knockout peptides;
  it does not (median processing score 0.567 vs 0.578 in wild type, 1.6% of predicted binders
  rejected vs 0.8%). The predictor's weakness is length, not trimming status: at 13 residues
  and above the discard rate is 33-39% in wild type and ERAP-knockout alike.
- The 82% novel-core fraction is an upper bound at this depth, not a settled estimate.
  Doubling the wild-type reference lowers it 7.1% relative and the curve has not plateaued.
  The affinity contrast does not depend on it: all three lesion arms were scored against the
  identical wild-type list.
- PXD056426 carries no spectral counts, so its length values cannot be depth-corrected
  the way PXD085470's can.
