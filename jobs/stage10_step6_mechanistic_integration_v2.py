
#!/usr/bin/env python3
"""
AACR Stage 10 v2 — Phase 6 mechanistic integration.

Inputs:
  reports/stage9/PXD066995_*_sample_peptide_observations.tsv
  reports/stage9/PXD066995_*_sample_design.tsv
  reports/stage7/ERAP1_peptide_source_proteome_link.tsv
  reports/stage7/ERAP1_all_accession_differential_elution.tsv

Outputs:
  reports/stage10_v2/

Statistical analyses:
  - Peptide-level detection and conditional-intensity effects
  - Source-gene-level detection and conditional-intensity effects
  - Fisher exact test for unpaired detection prevalence
  - Mann-Whitney U for exploratory unpaired conditional intensity
  - Exact McNemar test for confirmed paired detection
  - Wilcoxon signed-rank for confirmed paired conditional intensity
  - Benjamini-Hochberg correction within analysis families
  - Spearman correlations and directional concordance
  - Fisher pathway ORA, strict and proxy backgrounds separately
  - Preranked GSEA-style pathway analysis

Important:
  - Pairing is NEVER inferred from bio1/bio2 labels.
  - Missing peptide quantities are not converted to zero intensity.
  - Only single-gene peptide-source assignments enter gene-level pathway tests.
  - Source-gene annotation is not source-protein abundance.
  - NMD causality is not inferred without transcript/splicing evidence.
  - Separate NMD and ERAP1 accessions cannot establish an interaction.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
import random
import re
import statistics
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

try:
    from scipy.stats import fisher_exact, mannwhitneyu, spearmanr, wilcoxon
except ImportError:
    raise SystemExit(
        "SciPy is required. Activate your .venv and run: "
        "python -m pip install scipy"
    )


# ---------------------------------------------------------------------
# SETTINGS AND MECHANISTIC MODULES
# ---------------------------------------------------------------------

OUT_REL = Path("reports") / "stage10_v2"
FDR_CUTOFF = 0.01
EMERGENCE_DELTA = 0.50
DEFAULT_PERMUTATIONS = 500
RANDOM_SEED = 20261229

MODULES = {
    "01_Antigen_processing_presentation": {
        "ERAP1", "ERAP2", "TAP1", "TAP2", "TAPBP", "TAPBPR",
        "B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F",
        "PSMB8", "PSMB9", "PSMB10", "PSME1", "PSME2",
        "PSMA1", "PSMA2", "PSMA3", "PSMB5", "PSMB6", "PSMB7",
        "PSMC1", "PSMC2", "PSMC3", "PSMD1", "PSMD2", "NLRC5",
        "CALR", "CANX", "PDIA3", "SEC61A1", "SEC61B",
    },
    "02_Interferon_inflammatory_signaling": {
        "IFNGR1", "IFNGR2", "IFNAR1", "IFNAR2", "IFNG",
        "JAK1", "JAK2", "STAT1", "STAT2", "IRF1", "IRF2",
        "IRF7", "IRF9", "NLRC5", "CXCL9", "CXCL10", "CXCL11",
        "GBP1", "GBP2", "GBP4", "ISG15", "MX1", "MX2",
        "OAS1", "OAS2", "OAS3", "IFIT1", "IFIT2", "IFIT3",
        "IFI6", "IFI27", "IFI35", "IFI44", "IFI44L",
        "DDX58", "IFIH1", "TRIM22", "STAT3", "SOCS1", "SOCS3",
    },
    "03_Costimulation_T_cell_activation": {
        "CD80", "CD86", "CD28", "CD40", "CD40LG",
        "TNFRSF9", "TNFRSF4", "ICOS", "CD70", "TNFRSF18",
        "ICOSLG", "CD2", "CD3D", "CD3E", "CD3G",
        "CD4", "CD8A", "CD8B", "IL2", "IL2RA",
        "IL7", "IL7R", "IL15", "IL15RA", "TRAC",
        "LCK", "ZAP70", "LAT", "LCP2", "CARD11",
    },
    "04_Immune_suppression_evasion_exhaustion": {
        "CD274", "PDCD1LG2", "PDCD1", "CTLA4", "LAG3",
        "HAVCR2", "TIGIT", "FOXP3", "TGFB1", "TGFB2",
        "TGFBR1", "TGFBR2", "IDO1", "IDO2", "IL10",
        "IL10RA", "IL10RB", "ARG1", "ARG2", "ENTPD1",
        "NT5E", "ADORA2A", "VTCN1", "VSIR", "BTLA",
        "TOX", "TOX2", "LAYN", "CXCR6", "MRC1",
    },
    "05_Protein_modification_NMD_proteasome_autophagy": {
        "SUMO1", "SUMO2", "SUMO3", "SAE1", "UBA2",
        "UBE2I", "SENP1", "SENP2", "SENP3", "SENP5",
        "UPF1", "UPF2", "UPF3A", "UPF3B", "SMG1",
        "SMG5", "SMG6", "SMG7", "SMG8", "SMG9",
        "RBM8A", "MAGOH", "EIF4A3", "CASC3", "DHX34",
        "RNPS1", "PNRC2", "GSPT1", "GSPT2",
        "PSMB5", "PSMB6", "PSMB7", "PSMB8", "PSMB9",
        "PSMB10", "PSME1", "PSME2", "PSME3",
        "BECN1", "ATG3", "ATG5", "ATG7", "ATG10",
        "ATG12", "ATG13", "ATG16L1", "ULK1", "ULK2",
        "MAP1LC3A", "MAP1LC3B", "GABARAP", "SQSTM1",
        "OPTN", "VCP", "LAMP1", "LAMP2",
    },
    "06_Tumor_stress_treatment_emergent_pathology": {
        "TP53", "ATM", "ATR", "CHEK1", "CHEK2",
        "BRCA1", "BRCA2", "RAD51", "GADD45A", "H2AFX",
        "CDKN1A", "CDKN2A", "CDKN2B", "RB1", "E2F1",
        "GLB1", "LMNB1", "HIF1A", "EPAS1",
        "VEGFA", "SLC2A1", "LDHA", "CA9", "EGLN1",
        "XBP1", "ATF4", "DDIT3", "HSPA5", "EIF2AK3",
        "ERN1", "ATF6", "DNAJB9", "HERPUD1",
        "BAX", "BCL2", "BCL2L1", "BBC3", "PMAIP1",
        "CASP3", "CASP8", "CASP9", "FAS", "FASLG",
        "JUN", "FOS", "HSP90AA1", "HSPA1A", "HSPA1B",
        "HMOX1", "NQO1", "TXN", "TXNRD1",
    },
}


# ---------------------------------------------------------------------
# BASIC FILE AND STATISTICAL HELPERS
# ---------------------------------------------------------------------

def timestamp():
    return datetime.now(timezone.utc).isoformat()


def norm(value):
    return re.sub(
        r"[^a-z0-9]+", "_", str(value or "").strip().lower()
    ).strip("_")


def clean(value):
    return str(value or "").strip()


def numeric(value):
    try:
        x = float(str(value).strip())
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def median(values):
    values = [float(x) for x in values if x is not None]
    return statistics.median(values) if values else None


def fmt(value):
    if value is None:
        return ""
    if isinstance(value, float):
        return "{:.10g}".format(value)
    return str(value)


def yes(value):
    return clean(value).lower() in {"yes", "true", "1", "confirmed"}


def genes_in(value):
    result = []
    for item in re.split(r"[;|]", str(value or "")):
        gene = item.strip().upper()
        if gene and gene not in result:
            result.append(gene)
    return result


def read_tsv(path):
    if not path.exists():
        return [], []

    try:
        with path.open(
            "r", encoding="utf-8-sig", errors="replace", newline=""
        ) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = list(reader.fieldnames or [])
            return [dict(row) for row in reader], fields
    except Exception as exc:
        print("WARNING reading {}: {}".format(path, exc), file=sys.stderr)
        return [], []


def write_tsv(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)

    if fields is None:
        fields = []
        for row in rows:
            for key in row:
                if key not in fields:
                    fields.append(key)

    if not fields:
        fields = ["status"]

    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({
                field: fmt(row.get(field, ""))
                for field in fields
            })


def write_text(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def find_col(fields, aliases):
    lookup = {norm(field): field for field in fields}
    for alias in aliases:
        if norm(alias) in lookup:
            return lookup[norm(alias)]
    return ""


def get(row, column):
    return row.get(column, "") if column else ""


def bh_adjust(pvalues):
    """Benjamini-Hochberg adjustment, keeping the original order."""
    result = [None] * len(pvalues)
    valid = [
        (i, p) for i, p in enumerate(pvalues)
        if p is not None and math.isfinite(p)
    ]
    valid.sort(key=lambda item: item[1])

    running = 1.0
    m = len(valid)

    for rank in range(m, 0, -1):
        index, pvalue = valid[rank - 1]
        candidate = min(1.0, pvalue * m / rank)
        running = min(running, candidate)
        result[index] = running

    return result


def add_bh(rows, p_field, q_field, group_fields):
    groups = defaultdict(list)

    for index, row in enumerate(rows):
        key = tuple(row.get(field, "") for field in group_fields)
        groups[key].append(index)

    for indices in groups.values():
        pvalues = [numeric(rows[i].get(p_field)) for i in indices]
        qvalues = bh_adjust(pvalues)
        for index, qvalue in zip(indices, qvalues):
            rows[index][q_field] = qvalue


def safe_spearman(x, y):
    """Filter missing/nonfinite values before correlation; never cast None."""
    pairs = []
    for a, b in zip(x, y):
        aa = numeric(a)
        bb = numeric(b)
        if aa is not None and bb is not None:
            pairs.append((aa, bb))

    if len(pairs) < 3:
        return len(pairs), None, None, "fewer_than_3_complete_pairs"

    xx = [p[0] for p in pairs]
    yy = [p[1] for p in pairs]

    if len(set(xx)) < 2 or len(set(yy)) < 2:
        return len(pairs), None, None, "constant_input"

    try:
        result = spearmanr(xx, yy)
        rho = numeric(result.statistic)
        pvalue = numeric(result.pvalue)
        return len(pairs), rho, pvalue, "computed"
    except Exception as exc:
        return len(pairs), None, None, "error:" + str(exc)


def safe_mannwhitney(a, b):
    if len(a) < 2 or len(b) < 2:
        return None
    try:
        return float(
            mannwhitneyu(a, b, alternative="two-sided", method="auto").pvalue
        )
    except Exception:
        return None


def safe_wilcoxon(a, b):
    if len(a) < 2 or len(a) != len(b):
        return None
    try:
        return float(
            wilcoxon(
                a, b,
                alternative="two-sided",
                zero_method="wilcox",
                method="auto",
            ).pvalue
        )
    except Exception:
        return None


def exact_mcnemar(discordant_a0_b1, discordant_a1_b0):
    """Two-sided exact binomial McNemar test."""
    n = discordant_a0_b1 + discordant_a1_b0
    if n == 0:
        return 1.0

    k = min(discordant_a0_b1, discordant_a1_b0)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / (2 ** n)
    return min(1.0, 2.0 * tail)


def normalize_sequence(value):
    return re.sub(r"[^A-Z]", "", str(value or "").upper())


# ---------------------------------------------------------------------
# PAIRING OVERRIDES
# ---------------------------------------------------------------------

def pairing_template(root, out):
    """
    Preserve an existing edited pairing file from Stage 10 if present.
    Otherwise create an unconfirmed template from Stage 9 design tables.
    """
    destination = out / "pairing_overrides.tsv"

    if destination.exists():
        return destination

    previous = (
        root / "reports" / "stage10" / "pairing_overrides.tsv"
    )

    if previous.exists():
        rows, fields = read_tsv(previous)
        write_tsv(destination, rows, fields)
        return destination

    rows = []

    for suffix, cv in [
        ("minus50", "CV_-50"),
        ("minus65", "CV_-65"),
    ]:
        path = (
            root / "reports" / "stage9" /
            "PXD066995_{}_sample_design.tsv".format(suffix)
        )
        design, _ = read_tsv(path)

        for row in design:
            sample = clean(row.get("sample_id"))
            match = re.search(r"(bio\d+)", sample, re.IGNORECASE)
            candidate = match.group(1).lower() if match else ""

            rows.append({
                "experiment": "PXD066995_" + cv,
                "sample_id": sample,
                "condition": clean(row.get("condition")),
                "candidate_pair_id": candidate,
                "pair_id": "",
                "pairing_confirmed": "no",
                "mapping_source": "",
                "notes": (
                    "Do not confirm from bio labels alone. Verify original "
                    "study design or sample metadata first."
                ),
            })

    write_tsv(
        destination,
        rows,
        [
            "experiment", "sample_id", "condition",
            "candidate_pair_id", "pair_id", "pairing_confirmed",
            "mapping_source", "notes",
        ],
    )
    return destination


def confirmed_pair_records(pair_rows, experiment, condition_a, condition_b):
    """
    Accept only explicit, user-confirmed pair IDs.
    Each pair must contain exactly one sample in each condition.
    """
    grouped = defaultdict(lambda: defaultdict(list))

    for row in pair_rows:
        if clean(row.get("experiment")) != experiment:
            continue
        if not yes(row.get("pairing_confirmed")):
            continue

        pair_id = clean(row.get("pair_id"))
        sample = clean(row.get("sample_id"))
        condition = clean(row.get("condition"))

        if pair_id and sample and condition:
            grouped[pair_id][norm(condition)].append(sample)

    result = []

    for pair_id, conditions in grouped.items():
        a = conditions.get(norm(condition_a), [])
        b = conditions.get(norm(condition_b), [])

        if len(a) == 1 and len(b) == 1:
            result.append((pair_id, a[0], b[0]))

    return result


# ---------------------------------------------------------------------
# BUILD SAMPLE-LEVEL PEPTIDE AND GENE MATRICES
# ---------------------------------------------------------------------

def load_cv_inputs(root, suffix):
    observation_path = (
        root / "reports" / "stage9" /
        "PXD066995_{}_sample_peptide_observations.tsv".format(suffix)
    )
    design_path = (
        root / "reports" / "stage9" /
        "PXD066995_{}_sample_design.tsv".format(suffix)
    )

    observations, observation_fields = read_tsv(observation_path)
    design, design_fields = read_tsv(design_path)

    return observations, observation_fields, design, design_fields


def build_sample_matrices(observations, design):
    """
    Make two independent matrices:
      peptide matrix: sample -> peptide -> log2 quantity
      gene matrix: sample -> unique source gene -> median peptide log2 quantity

    Multiple peptides for one gene/sample are summarized by median.
    Multiple gene assignments are excluded from the primary gene matrix.
    """
    sample_conditions = {}
    for row in design:
        sample = clean(row.get("sample_id"))
        condition = clean(row.get("condition"))
        if sample and condition:
            sample_conditions[sample] = condition

    peptide_values = defaultdict(lambda: defaultdict(list))
    gene_values = defaultdict(lambda: defaultdict(list))
    ambiguous = []

    for row in observations:
        sample = clean(row.get("sample_id"))
        peptide = normalize_sequence(row.get("peptide_sequence"))
        log_quantity = numeric(row.get("conditional_log2_quantity"))

        if not sample or not peptide:
            continue
        if log_quantity is None:
            continue

        peptide_values[sample][peptide].append(log_quantity)

        source_genes = genes_in(row.get("source_gene"))

        if len(source_genes) == 1:
            gene_values[sample][source_genes[0]].append(log_quantity)
        else:
            ambiguous.append({
                "sample_id": sample,
                "peptide_sequence": peptide,
                "source_gene_annotation": row.get("source_gene", ""),
                "source_gene_count": len(source_genes),
                "reason": (
                    "no_gene_annotation" if not source_genes
                    else "multiple_source_gene_assignments"
                ),
            })

    peptide_matrix = {
        sample: {
            entity: median(values)
            for entity, values in entities.items()
        }
        for sample, entities in peptide_values.items()
    }

    gene_matrix = {
        sample: {
            entity: median(values)
            for entity, values in entities.items()
        }
        for sample, entities in gene_values.items()
    }

    return sample_conditions, peptide_matrix, gene_matrix, ambiguous


def choose_contrasts(sample_conditions):
    conditions = sorted(set(sample_conditions.values()))

    controls = [
        x for x in conditions
        if any(token in x.lower() for token in (
            "control", "ctrl", "vehicle", "dmso"
        ))
    ]

    if controls:
        baseline = controls[0]
        return [
            (baseline, condition)
            for condition in conditions
            if condition != baseline
        ]

    if len(conditions) == 2:
        return [(conditions[0], conditions[1])]

    return []


# ---------------------------------------------------------------------
# PEPTIDE-LEVEL AND GENE-LEVEL TESTS
# ---------------------------------------------------------------------

def analyze_entities(
    matrix,
    sample_conditions,
    pair_rows,
    experiment,
    effect_level,
):
    """
    For each entity and contrast, compute:

      Detection:
        - prevalence in each arm
        - unpaired Fisher exact test
        - paired exact McNemar test when confirmed pairs exist

      Conditional intensity:
        - median among detected samples
        - unpaired Mann-Whitney test
        - paired Wilcoxon among pairs detected in both arms

    Missing observations count as not detected for the detection endpoint.
    They are never assigned zero intensity.
    """
    contrasts = choose_contrasts(sample_conditions)
    entities = sorted({
        entity
        for sample_values in matrix.values()
        for entity in sample_values
    })

    all_rows = []
    pairing_audit = []

    for condition_a, condition_b in contrasts:
        samples_a = sorted([
            sample for sample, condition in sample_conditions.items()
            if condition == condition_a
        ])
        samples_b = sorted([
            sample for sample, condition in sample_conditions.items()
            if condition == condition_b
        ])

        pair_records = confirmed_pair_records(
            pair_rows, experiment, condition_a, condition_b
        )

        pairing_audit.append({
            "experiment": experiment,
            "effect_level": effect_level,
            "condition_A": condition_a,
            "condition_B": condition_b,
            "biological_sample_labels_A": len(samples_a),
            "biological_sample_labels_B": len(samples_b),
            "explicitly_confirmed_pairs": len(pair_records),
            "paired_detection_test_eligible": (
                "yes" if len(pair_records) >= 1 else "no"
            ),
            "paired_intensity_test_eligible": (
                "potentially; requires at least 2 pairs detected in both arms"
                if len(pair_records) >= 2 else "no"
            ),
            "pairing_source": (
                "pairing_overrides.tsv" if pair_records
                else "no confirmed pairs"
            ),
        })

        for entity in entities:
            observed_a = [
                matrix.get(sample, {}).get(entity)
                for sample in samples_a
            ]
            observed_b = [
                matrix.get(sample, {}).get(entity)
                for sample in samples_b
            ]

            # Missing is absence for detection, never zero intensity.
            detected_a = [x is not None for x in observed_a]
            detected_b = [x is not None for x in observed_b]

            count_a = sum(detected_a)
            count_b = sum(detected_b)

            prevalence_a = (
                count_a / len(samples_a) if samples_a else None
            )
            prevalence_b = (
                count_b / len(samples_b) if samples_b else None
            )

            delta_detection = (
                prevalence_b - prevalence_a
                if prevalence_a is not None and prevalence_b is not None
                else None
            )

            intensity_a = [x for x in observed_a if x is not None]
            intensity_b = [x for x in observed_b if x is not None]

            median_a = median(intensity_a)
            median_b = median(intensity_b)

            delta_intensity = (
                median_b - median_a
                if median_a is not None and median_b is not None
                else None
            )

            # Unpaired detection test.
            fisher_detection_p = None
            if samples_a and samples_b:
                try:
                    fisher_detection_p = float(
                        fisher_exact(
                            [
                                [count_a, len(samples_a) - count_a],
                                [count_b, len(samples_b) - count_b],
                            ],
                            alternative="two-sided",
                        ).pvalue
                    )
                except Exception:
                    pass

            # Unpaired conditional intensity test.
            mannwhitney_p = safe_mannwhitney(
                intensity_a, intensity_b
            )

            # Paired detection and intensity tests.
            paired_a_detect = []
            paired_b_detect = []
            paired_intensity_a = []
            paired_intensity_b = []

            for pair_id, sample_a, sample_b in pair_records:
                value_a = matrix.get(sample_a, {}).get(entity)
                value_b = matrix.get(sample_b, {}).get(entity)

                paired_a_detect.append(value_a is not None)
                paired_b_detect.append(value_b is not None)

                if value_a is not None and value_b is not None:
                    paired_intensity_a.append(value_a)
                    paired_intensity_b.append(value_b)

            discordant_a0_b1 = sum(
                1 for a, b in zip(paired_a_detect, paired_b_detect)
                if not a and b
            )
            discordant_a1_b0 = sum(
                1 for a, b in zip(paired_a_detect, paired_b_detect)
                if a and not b
            )

            mcnemar_p = (
                exact_mcnemar(discordant_a0_b1, discordant_a1_b0)
                if pair_records else None
            )

            wilcoxon_p = safe_wilcoxon(
                paired_intensity_a, paired_intensity_b
            )

            paired_intensity_differences = [
                b - a
                for a, b in zip(
                    paired_intensity_a, paired_intensity_b
                )
            ]

            all_rows.append({
                "experiment": experiment,
                "effect_level": effect_level,
                "contrast": "{}_vs_{}".format(condition_b, condition_a),
                "condition_A": condition_a,
                "condition_B": condition_b,
                "entity": entity,
                "n_samples_A": len(samples_a),
                "n_samples_B": len(samples_b),
                "detected_A": count_a,
                "detected_B": count_b,
                "detection_prevalence_A": prevalence_a,
                "detection_prevalence_B": prevalence_b,
                "detection_prevalence_delta_B_minus_A": delta_detection,
                "conditional_intensity_n_A": len(intensity_a),
                "conditional_intensity_n_B": len(intensity_b),
                "conditional_median_log2_A": median_a,
                "conditional_median_log2_B": median_b,
                "conditional_intensity_delta_log2_B_minus_A": delta_intensity,
                "unpaired_detection_fisher_p": fisher_detection_p,
                "unpaired_intensity_mannwhitney_p": mannwhitney_p,
                "confirmed_pair_count": len(pair_records),
                "paired_detection_discordant_A0_B1": discordant_a0_b1,
                "paired_detection_discordant_A1_B0": discordant_a1_b0,
                "paired_detection_mcnemar_p": mcnemar_p,
                "paired_intensity_complete_pair_count": len(
                    paired_intensity_differences
                ),
                "paired_intensity_median_difference_B_minus_A": median(
                    paired_intensity_differences
                ),
                "paired_intensity_wilcoxon_p": wilcoxon_p,
                "paired_test_status": (
                    "confirmed_pairs_used"
                    if pair_records else
                    "not_run_pairing_unconfirmed"
                ),
                "detection_definition": (
                    "Stage 9 qualified observation: valid sequence, "
                    "identification FDR flag, q-value <= 0.01, positive quantity"
                ),
                "intensity_definition": (
                    "log2 quantity among detected samples only; "
                    "missing values are not imputed"
                ),
            })

    for p_field, q_field in [
        ("unpaired_detection_fisher_p", "unpaired_detection_fisher_q"),
        ("unpaired_intensity_mannwhitney_p", "unpaired_intensity_mannwhitney_q"),
        ("paired_detection_mcnemar_p", "paired_detection_mcnemar_q"),
        ("paired_intensity_wilcoxon_p", "paired_intensity_wilcoxon_q"),
    ]:
        add_bh(
            all_rows,
            p_field,
            q_field,
            ["experiment", "effect_level", "contrast"],
        )

    return all_rows, pairing_audit, contrasts


# ---------------------------------------------------------------------
# SOURCE-PROTEIN UNIVERSE AND FISHER ORA
# ---------------------------------------------------------------------

def load_strict_source_universe(root):
    """
    Expected file:
      data/reference/detectable_source_protein_universe.tsv

    Required:
      experiment, contrast, gene, matched_experiment, evidence_source

    `matched_experiment` must be yes only if the measured proteome and
    peptide study/contrast are appropriately matched.
    """
    path = (
        root / "data" / "reference" /
        "detectable_source_protein_universe.tsv"
    )
    rows, fields = read_tsv(path)
    universes = defaultdict(set)

    if not rows:
        return universes, path

    c_exp = find_col(fields, ["experiment", "accession"])
    c_cv = find_col(fields, ["cv"])
    c_contrast = find_col(fields, ["contrast"])
    c_gene = find_col(fields, ["gene", "source_gene"])
    c_match = find_col(fields, ["matched_experiment", "matched"])

    for row in rows:
        if not yes(get(row, c_match)):
            continue

        experiment = clean(get(row, c_exp))
        cv = clean(get(row, c_cv))
        contrast = clean(get(row, c_contrast))
        gene = clean(get(row, c_gene)).upper()

        if experiment == "PXD066995" and cv:
            experiment = "PXD066995_" + cv

        if experiment and contrast and gene:
            universes[(experiment, contrast)].add(gene)

    return universes, path


def fisher_module_tests(selected, universe, modules):
    selected = set(selected) & set(universe)
    universe = set(universe)
    results = []

    if not universe:
        return results

    for module, module_genes in sorted(modules.items()):
        pathway = set(module_genes) & universe
        if not pathway:
            continue

        overlap = selected & pathway
        a = len(overlap)
        b = len(selected - pathway)
        c = len(pathway - selected)
        d = len(universe - selected - pathway)

        try:
            test = fisher_exact(
                [[a, b], [c, d]],
                alternative="greater",
            )
            pvalue = float(test.pvalue)
            odds = float(test.statistic)
        except Exception:
            pvalue = None
            odds = None

        results.append({
            "module": module,
            "selected_gene_count": len(selected),
            "universe_gene_count": len(universe),
            "module_genes_in_universe": len(pathway),
            "overlap_count": a,
            "overlap_genes": ";".join(sorted(overlap)),
            "odds_ratio": odds,
            "fisher_p": pvalue,
        })

    return results


def run_fisher_ora(gene_effects, root, out, modules):
    strict_universe, universe_path = load_strict_source_universe(root)

    strict_rows = []
    proxy_rows = []
    template_rows = []

    groups = defaultdict(list)
    for row in gene_effects:
        groups[
            (row["experiment"], row["contrast"])
        ].append(row)

    for (experiment, contrast), rows in sorted(groups.items()):
        observed_genes = {
            clean(row["entity"]).upper()
            for row in rows
            if clean(row.get("entity"))
        }

        emergent_genes = {
            clean(row["entity"]).upper()
            for row in rows
            if numeric(row.get("detection_prevalence_delta_B_minus_A")) is not None
            and numeric(row.get("detection_prevalence_delta_B_minus_A")) >= EMERGENCE_DELTA
        }

        for gene in sorted(observed_genes):
            template_rows.append({
                "experiment": experiment,
                "contrast": contrast,
                "gene": gene,
                "matched_experiment": "no",
                "evidence_source": "",
                "instructions": (
                    "Only set matched_experiment=yes when a source proteome "
                    "was experimentally measured in a compatible design."
                ),
            })

        strict = strict_universe.get((experiment, contrast), set())

        if strict:
            tested = fisher_module_tests(
                emergent_genes, strict, modules
            )
            for row in tested:
                row.update({
                    "experiment": experiment,
                    "contrast": contrast,
                    "background_type": "matched_detectable_source_proteome",
                    "test_status": "tested",
                    "source_universe_file": str(universe_path),
                })
                strict_rows.append(row)
        else:
            # Explicitly mark the strict test as unavailable.
            for module in modules:
                strict_rows.append({
                    "experiment": experiment,
                    "contrast": contrast,
                    "module": module,
                    "selected_gene_count": len(emergent_genes),
                    "universe_gene_count": "",
                    "module_genes_in_universe": "",
                    "overlap_count": "",
                    "overlap_genes": "",
                    "odds_ratio": "",
                    "fisher_p": "",
                    "background_type": "matched_detectable_source_proteome",
                    "test_status": "NOT_TESTED_NO_MATCHED_SOURCE_PROTEOME_UNIVERSE",
                    "source_universe_file": str(universe_path),
                })

        # Proxy sensitivity analysis only; never label this the source-proteome universe.
        proxy = fisher_module_tests(
            emergent_genes, observed_genes, modules
        )
        for row in proxy:
            row.update({
                "experiment": experiment,
                "contrast": contrast,
                "background_type": "observed_ligand_source_gene_proxy",
                "test_status": "exploratory_proxy_only",
            })
            proxy_rows.append(row)

    add_bh(
        strict_rows,
        "fisher_p",
        "fisher_q",
        ["experiment", "contrast", "background_type"],
    )
    add_bh(
        proxy_rows,
        "fisher_p",
        "fisher_q",
        ["experiment", "contrast", "background_type"],
    )

    write_tsv(out / "pathway_ora_FISHER_STRICT.tsv", strict_rows)
    write_tsv(out / "pathway_ora_FISHER_PROXY_EXPLORATORY.tsv", proxy_rows)
    write_tsv(
        out / "source_protein_universe_TEMPLATE.tsv",
        template_rows,
        [
            "experiment", "contrast", "gene",
            "matched_experiment", "evidence_source", "instructions",
        ],
    )

    return strict_rows, proxy_rows


# ---------------------------------------------------------------------
# PRERANKED GSEA-STYLE ANALYSIS
# ---------------------------------------------------------------------

def running_enrichment_score(ranked, gene_set):
    genes = [gene for gene, _ in ranked]
    scores = {gene: abs(score) for gene, score in ranked}
    hits = set(genes) & set(gene_set)

    if not hits or len(hits) == len(genes):
        return 0.0

    hit_total = sum(scores[g] for g in hits)
    if hit_total <= 0:
        hit_total = float(len(hits))
        scores = {gene: 1.0 for gene in genes}

    miss_step = 1.0 / (len(genes) - len(hits))
    running = 0.0
    max_run = -1.0
    min_run = 1.0

    for gene in genes:
        if gene in hits:
            running += scores[gene] / hit_total
        else:
            running -= miss_step

        max_run = max(max_run, running)
        min_run = min(min_run, running)

    return max_run if abs(max_run) >= abs(min_run) else min_run


def gsea_style(ranked, modules, permutations, rng):
    ranked = [
        (gene, score)
        for gene, score in ranked
        if score is not None and math.isfinite(score)
    ]
    ranked.sort(key=lambda item: item[1], reverse=True)

    universe = [gene for gene, _ in ranked]
    if len(universe) < 10:
        return []

    results = []

    for module, members in sorted(modules.items()):
        overlap = set(members) & set(universe)
        if len(overlap) < 3:
            continue

        observed = running_enrichment_score(ranked, overlap)
        null = []

        for _ in range(permutations):
            random_set = set(
                rng.sample(universe, min(len(overlap), len(universe)))
            )
            null.append(running_enrichment_score(ranked, random_set))

        same_sign = [
            score for score in null
            if (score >= 0) == (observed >= 0)
        ]
        mean_abs_null = (
            statistics.mean(abs(x) for x in same_sign)
            if same_sign else None
        )
        nes = (
            observed / mean_abs_null
            if mean_abs_null not in (None, 0) else None
        )
        pvalue = (
            1 + sum(1 for x in null if abs(x) >= abs(observed))
        ) / (1 + len(null))

        leading = []
        if observed >= 0:
            for gene, _ in ranked:
                if gene in overlap:
                    leading.append(gene)
                if len(leading) >= 25:
                    break
        else:
            for gene, _ in reversed(ranked):
                if gene in overlap:
                    leading.append(gene)
                if len(leading) >= 25:
                    break

        results.append({
            "module": module,
            "ranked_gene_count": len(universe),
            "module_genes_in_ranked_list": len(overlap),
            "enrichment_score": observed,
            "normalized_enrichment_score": nes,
            "permutation_p": pvalue,
            "leading_edge_genes": ";".join(leading),
            "method": "weighted_running_sum_gene_set_permutation",
            "interpretation": (
                "GSEA-style analysis of observed ligand-source genes; "
                "not whole-transcriptome fgsea."
            ),
        })

    return results


def run_gsea(gene_effects, out, modules, permutations):
    rng = random.Random(RANDOM_SEED)
    results = []
    grouped = defaultdict(list)

    for row in gene_effects:
        grouped[
            (row["experiment"], row["contrast"])
        ].append(row)

    for (experiment, contrast), rows in sorted(grouped.items()):
        for metric, field in [
            ("detection_prevalence", "detection_prevalence_delta_B_minus_A"),
            ("conditional_intensity", "conditional_intensity_delta_log2_B_minus_A"),
        ]:
            ranked = []

            for row in rows:
                score = numeric(row.get(field))
                gene = clean(row.get("entity")).upper()
                if gene and score is not None:
                    ranked.append((gene, score))

            if not ranked:
                continue

            tested = gsea_style(ranked, modules, permutations, rng)

            for row in tested:
                row.update({
                    "experiment": experiment,
                    "contrast": contrast,
                    "ranking_metric": metric,
                    "ranked_universe": (
                        "observed unambiguously assigned ligand-source genes"
                    ),
                })
                results.append(row)

    add_bh(
        results,
        "permutation_p",
        "permutation_q",
        ["experiment", "contrast", "ranking_metric"],
    )

    write_tsv(out / "pathway_preranked_GSEA_STYLE.tsv", results)
    return results


# ---------------------------------------------------------------------
# SPEARMAN AND CROSS-SETTING DIRECTIONAL CONCORDANCE
# ---------------------------------------------------------------------

def compare_cv_settings(peptide_rows, gene_rows, out):
    results = []

    for level, rows in [
        ("peptide", peptide_rows),
        ("gene", gene_rows),
    ]:
        for metric, field in [
            ("detection_prevalence", "detection_prevalence_delta_B_minus_A"),
            ("conditional_intensity", "conditional_intensity_delta_log2_B_minus_A"),
        ]:
            left = {
                row["entity"]: numeric(row.get(field))
                for row in rows
                if row["experiment"] == "PXD066995_CV_-50"
            }
            right = {
                row["entity"]: numeric(row.get(field))
                for row in rows
                if row["experiment"] == "PXD066995_CV_-65"
            }

            common = sorted(
                entity for entity in set(left) & set(right)
                if left[entity] is not None and right[entity] is not None
            )
            x = [left[entity] for entity in common]
            y = [right[entity] for entity in common]

            n, rho, pvalue, status = safe_spearman(x, y)
            nonzero = [
                (a, b) for a, b in zip(x, y)
                if a != 0 and b != 0
            ]
            same = sum(
                1 for a, b in nonzero
                if (a > 0) == (b > 0)
            )

            results.append({
                "comparison": "PXD066995_CV_-50_vs_CV_-65",
                "effect_level": level,
                "metric": metric,
                "shared_entities_with_effects": n,
                "spearman_rho": rho,
                "spearman_p": pvalue,
                "spearman_status": status,
                "same_direction_count": same,
                "nonzero_direction_count": len(nonzero),
                "directional_agreement_fraction": (
                    same / len(nonzero) if nonzero else None
                ),
                "replication_class": (
                    "within_accession_CV_setting_concordance"
                ),
                "interpretation": (
                    "CV settings belong to the same accession and are not "
                    "independent publication-level replication."
                ),
            })

    write_tsv(out / "cross_CV_Spearman_directional_agreement.tsv", results)
    return results


def analyze_erap1_spearman(root, out):
    path = (
        root / "reports" / "stage7" /
        "ERAP1_peptide_source_proteome_link.tsv"
    )
    rows, fields = read_tsv(path)

    c_acc = find_col(fields, ["accession"])
    c_contrast = find_col(fields, ["contrast"])
    c_peptide = find_col(fields, ["peptide_sequence", "sequence"])
    c_gene = find_col(fields, ["source_gene", "gene", "genes"])
    c_peptide_fc = find_col(
        fields,
        [
            "median_centered_log2fc",
            "conditional_intensity_log2fc",
            "peptide_log2fc",
            "log2fc",
        ],
    )
    c_protein_fc = find_col(
        fields,
        [
            "proteome_log2fc_inhibitor_vs_wt",
            "source_proteome_log2fc",
            "source_protein_log2fc",
        ],
    )

    grouped = defaultdict(lambda: {
        "peptide_effects": [],
        "protein_effects": [],
        "peptides": set(),
    })

    for row in rows:
        accession = clean(get(row, c_acc)).upper()
        contrast = clean(get(row, c_contrast)).lower()

        if "wt_erap1i" not in contrast:
            continue

        gene_list = genes_in(get(row, c_gene))
        if len(gene_list) != 1:
            continue

        gene = gene_list[0]
        peptide = clean(get(row, c_peptide))
        peptide_effect = numeric(get(row, c_peptide_fc))
        protein_effect = numeric(get(row, c_protein_fc))

        item = grouped[(accession, gene)]
        if peptide_effect is not None:
            item["peptide_effects"].append(peptide_effect)
        if protein_effect is not None:
            item["protein_effects"].append(protein_effect)
        if peptide:
            item["peptides"].add(peptide)

    gene_rows = []

    for (accession, gene), item in sorted(grouped.items()):
        gene_rows.append({
            "accession": accession,
            "gene": gene,
            "unique_peptide_count": len(item["peptides"]),
            "median_peptide_effect": median(item["peptide_effects"]),
            "median_source_protein_effect": median(item["protein_effects"]),
            "peptide_effect_n": len(item["peptide_effects"]),
            "source_protein_effect_n": len(item["protein_effects"]),
            "source_protein_pairing_status": (
                "condition_level_cross_accession_adjustment_not_paired"
            ),
        })

    correlation_rows = []

    for accession in sorted({
        row["accession"] for row in gene_rows
    }):
        subset = [
            row for row in gene_rows
            if row["accession"] == accession
            and numeric(row.get("median_peptide_effect")) is not None
            and numeric(row.get("median_source_protein_effect")) is not None
        ]

        n, rho, pvalue, status = safe_spearman(
            [row["median_peptide_effect"] for row in subset],
            [row["median_source_protein_effect"] for row in subset],
        )

        correlation_rows.append({
            "comparison": accession + "_peptide_vs_source_protein",
            "genes_with_both_effects": n,
            "spearman_rho": rho,
            "spearman_p": pvalue,
            "status": status,
            "interpretation": (
                "Exploratory gene-level association. Protein measurements "
                "are condition-level and are not paired to ligandome samples."
            ),
        })

    # Cross-accession gene-level peptide effect correlation.
    for metric in [
        "median_peptide_effect",
        "median_source_protein_effect",
    ]:
        left = {
            row["gene"]: numeric(row.get(metric))
            for row in gene_rows if row["accession"] == "PXD054491"
        }
        right = {
            row["gene"]: numeric(row.get(metric))
            for row in gene_rows if row["accession"] == "PXD054494"
        }

        common = sorted(
            gene for gene in set(left) & set(right)
            if left[gene] is not None and right[gene] is not None
        )
        n, rho, pvalue, status = safe_spearman(
            [left[g] for g in common],
            [right[g] for g in common],
        )

        correlation_rows.append({
            "comparison": "PXD054491_vs_PXD054494_" + metric,
            "genes_with_both_effects": n,
            "spearman_rho": rho,
            "spearman_p": pvalue,
            "status": status,
            "interpretation": (
                "Related ERAP1 accessions; not independent publication-level "
                "replication. Source-protein measurements remain exploratory."
            ),
        })

    write_tsv(out / "ERAP1_gene_level_effects_v2.tsv", gene_rows)
    write_tsv(out / "ERAP1_Spearman_v2.tsv", correlation_rows)

    # Also compare exact shared peptides directly from the Stage 7 differential table.
    differential_path = (
        root / "reports" / "stage7" /
        "ERAP1_all_accession_differential_elution.tsv"
    )
    diff_rows, diff_fields = read_tsv(differential_path)

    d_acc = find_col(diff_fields, ["accession"])
    d_contrast = find_col(diff_fields, ["contrast"])
    d_peptide = find_col(diff_fields, ["peptide_sequence", "sequence"])
    d_effect = find_col(
        diff_fields,
        [
            "median_centered_log2fc",
            "conditional_intensity_log2fc",
            "peptide_log2fc",
            "log2fc",
        ],
    )

    effect_by_accession = defaultdict(dict)

    for row in diff_rows:
        accession = clean(get(row, d_acc)).upper()
        contrast = clean(get(row, d_contrast)).lower()
        peptide = normalize_sequence(get(row, d_peptide))
        effect = numeric(get(row, d_effect))

        if "wt_erap1i" in contrast and peptide and effect is not None:
            effect_by_accession[accession][peptide] = effect

    left = effect_by_accession.get("PXD054491", {})
    right = effect_by_accession.get("PXD054494", {})
    common = sorted(set(left) & set(right))
    n, rho, pvalue, status = safe_spearman(
        [left[p] for p in common],
        [right[p] for p in common],
    )

    nonzero = [
        (left[p], right[p]) for p in common
        if left[p] != 0 and right[p] != 0
    ]
    same = sum(
        1 for a, b in nonzero if (a > 0) == (b > 0)
    )

    correlation_rows.append({
        "comparison": "PXD054491_vs_PXD054494_shared_peptides",
        "genes_with_both_effects": n,
        "shared_peptide_count": len(common),
        "spearman_rho": rho,
        "spearman_p": pvalue,
        "status": status,
        "directional_agreement_fraction": (
            same / len(nonzero) if nonzero else None
        ),
        "interpretation": (
            "Peptide-level concordance across related ERAP1 accessions; "
            "not independent publication-level replication."
        ),
    })

    write_tsv(out / "ERAP1_Spearman_v2.tsv", correlation_rows)

    return {
        "gene_rows": len(gene_rows),
        "correlations": correlation_rows,
    }


# ---------------------------------------------------------------------
# JOINT NMD x ERAP1 HYPOTHESIS
# ---------------------------------------------------------------------

def write_joint_hypotheses(out):
    rows = [
        {
            "hypothesis": "SMG1 inhibition changes the available antigen substrate pool",
            "upstream_perturbation": "SMG1 inhibition / NMD disruption",
            "source_layer": "NMD-sensitive transcripts, premature termination codons, alternative splice products, noncanonical ORFs",
            "processing_layer": "TAP transport, ERAP trimming, HLA loading and editing",
            "measured_endpoint": "Newly detected or altered HLA-presented peptides",
            "current_evidence": "PXD066995 sample-resolved ligand observations and FASTA source annotations",
            "missing_evidence": "Matched RNA/splice/PTC evidence, source-proteome background, independent validation",
            "status": "Testable hypothesis; not causal proof",
        },
        {
            "hypothesis": "ERAP1 changes which supplied peptides survive trimming and HLA loading",
            "upstream_perturbation": "ERAP1 inhibition or knockout",
            "source_layer": "Source-protein abundance and peptide substrate supply",
            "processing_layer": "ERAP1-dependent peptide trimming and repertoire selection",
            "measured_endpoint": "Peptide detection and conditional intensity changes",
            "current_evidence": "PXD054491/PXD054494 ligand contrasts and PXD060572 whole-proteome companion",
            "missing_evidence": "Verified PXD060572 condition map and knockout-specific source-protein effects",
            "status": "Partially tested",
        },
        {
            "hypothesis": "NMD disruption and ERAP1 perturbation interact to reshape the ligandome",
            "upstream_perturbation": "2x2 SMG1 inhibition x ERAP1 perturbation",
            "source_layer": "Altered transcript and peptide substrate supply",
            "processing_layer": "ERAP1 trimming of the altered substrate pool",
            "measured_endpoint": "Interaction-specific peptide detection and conditional abundance",
            "current_evidence": "Separate PXD066995 and ERAP1 datasets only",
            "missing_evidence": "Same-model factorial experiment with matched biological replicates",
            "status": "Joint hypothesis only; interaction NOT tested by cross-accession overlay",
            "recommended_test": (
                "For detection: logistic mixed model with NMD + ERAP1 + NMD:ERAP1. "
                "For conditional intensity: separate linear mixed model among detected samples. "
                "Include biological replicate/batch structure."
            ),
        },
    ]

    write_tsv(out / "joint_NMD_ERAP1_hypothesis_matrix.tsv", rows)


# ---------------------------------------------------------------------
# RESEARCHER-FACING BRIEF
# ---------------------------------------------------------------------

def write_brief(out, nmd_summary, cv_replication, erap_summary,
                strict_ora, proxy_ora, gsea_rows):
    lines = [
        "# Stage 10 v2 — Phase 6 mechanistic integration",
        "",
        "Generated: {}".format(timestamp()),
        "",
        "## Scientific objective",
        "",
        "This project integrates the original 34-accession immunopeptidomics "
        "program. Its central question is why treatment changes the HLA "
        "peptides displayed by a cell: altered peptide detection, altered "
        "conditional intensity, altered source-protein abundance, or altered "
        "antigen processing.",
        "",
        "## NMD sample-level analyses",
        "",
    ]

    for cv, result in nmd_summary.items():
        lines.extend([
            "### {}".format(cv),
            "",
            "- Conditions: {}".format(result.get("conditions")),
            "- Peptide-level result rows: {}".format(
                result.get("peptide_rows", 0)
            ),
            "- Unique source-gene effect rows: {}".format(
                result.get("gene_rows", 0)
            ),
            "- Confirmed pairs: {}".format(
                result.get("confirmed_pairs", 0)
            ),
            "- Contrast: {}".format(result.get("contrasts")),
            "",
        ])

    lines.extend([
        "## Statistical tests",
        "",
        "- Fisher exact test on unpaired detection prevalence.",
        "- Mann-Whitney U on conditional peptide/gene intensity among detected samples.",
        "- Exact McNemar test on detection only when sample pairs are confirmed.",
        "- Wilcoxon signed-rank on conditional intensity only for confirmed pairs detected in both arms.",
        "- Spearman correlation for concordance across CV settings and ERAP1 accessions.",
        "- Benjamini-Hochberg correction within each experiment, contrast, endpoint, and pathway family.",
        "",
        "A non-significant result is not evidence of no biological effect, "
        "particularly with small sample counts. Paired tests are not run "
        "unless pair IDs are explicitly confirmed.",
        "",
        "## Pathway enrichment",
        "",
        "- Strict Fisher ORA requires an experimentally measured, "
        "contrast-matched detectable source-protein universe.",
        "- If that universe is unavailable, strict ORA is marked NOT TESTED.",
        "- A separate proxy ORA uses observed ligand-source genes as background "
        "and must not be described as source-proteome-background enrichment.",
        "- Preranked GSEA-style output uses the observed, unambiguously assigned "
        "ligand-source gene list; it is not whole-transcriptome fgsea.",
        "",
        "## Cross-CV comparisons",
        "",
        "CV -50 and CV -65 are compared for gene- and peptide-level directional "
        "concordance. They are settings within one PXD066995 study, not "
        "independent publication-level replication.",
        "",
        "## ERAP1 correlations",
        "",
        "ERAP1 correlations exclude missing/nonfinite effects. No missing "
        "effect is imputed as zero. The existing source-protein values are "
        "condition-level and not paired to the ligandome samples, so "
        "peptide-versus-protein Spearman results remain exploratory.",
        "",
        "## Joint NMD x ERAP1 hypothesis",
        "",
        "The proposed mechanism is that SMG1/NMD disruption changes the "
        "available peptide substrate pool, while ERAP1 changes which "
        "substrates survive trimming and HLA loading. The current data are "
        "separate studies and cannot estimate a treatment interaction. "
        "A same-model 2x2 factorial experiment is required.",
        "",
        "## Research validation gates",
        "",
        "1. Verify biological sample pairing in the original PXD066995 design.",
        "2. Obtain a matched experimentally detectable source-proteome universe for NMD ORA.",
        "3. Map candidate peptide-source genes to RNA-seq, transcript, splice-junction, and PTC evidence.",
        "4. Verify PXD060572 sample-to-condition labels before using protein effects.",
        "5. Validate HLA restriction and, for priority candidates, T-cell or targeted-MS recognition.",
        "",
        "## Output interpretation",
        "",
        "- STRICT ORA rows with `NOT_TESTED` are intentionally not p-values.",
        "- PROXY ORA is hypothesis-generating only.",
        "- Paired p-values are blank when pairing is unconfirmed or sample size is insufficient.",
        "- A source-gene annotation is not independent protein abundance.",
        "- The joint NMD x ERAP1 interaction remains untested.",
        "",
        "## Summary",
        "",
        "- Strict ORA rows: {}".format(len(strict_ora)),
        "- Proxy ORA rows: {}".format(len(proxy_ora)),
        "- GSEA-style rows: {}".format(len(gsea_rows)),
        "- CV concordance rows: {}".format(len(cv_replication)),
        "- ERAP1 correlation rows: {}".format(
            len(erap_summary.get("correlations", []))
        ),
    ])

    write_text(out / "STEP6_RESEARCHER_BRIEF_v2.md", "\n".join(lines) + "\n")


# ---------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="AACR Stage 10 v2 — robust Phase 6 mechanistic integration"
    )
    parser.add_argument("--repo", default=".")
    parser.add_argument("--permutations", type=int, default=DEFAULT_PERMUTATIONS)
    args = parser.parse_args()

    root = Path(args.repo).resolve()
    if not root.exists():
        raise SystemExit("Repository not found: {}".format(root))

    out = root / OUT_REL
    out.mkdir(parents=True, exist_ok=True)

    print("\nAACR Stage 10 v2 — Phase 6 mechanistic integration")
    print("Repository: {}".format(root))
    print("Output:     {}".format(out))

    # 1. Pairing file.
    pair_path = pairing_template(root, out)
    pair_rows, _ = read_tsv(pair_path)
    print("\nPairing override file: {}".format(pair_path))

    # 2. NMD CV processing.
    all_peptide_rows = []
    all_gene_rows = []
    all_pairing_audits = []
    all_ambiguous = []
    nmd_summary = {}

    for suffix, cv in [
        ("minus50", "CV_-50"),
        ("minus65", "CV_-65"),
    ]:
        print("\nProcessing PXD066995 {}...".format(cv))

        observations, obs_fields, design, design_fields = load_cv_inputs(
            root, suffix
        )

        if not observations or not design:
            nmd_summary[cv] = {
                "status": "missing Stage 9 sample-resolved data",
                "peptide_rows": 0,
                "gene_rows": 0,
                "confirmed_pairs": 0,
                "conditions": [],
                "contrasts": [],
            }
            print("WARNING: Stage 9 inputs missing for {}".format(cv))
            continue

        sample_conditions, peptide_matrix, gene_matrix, ambiguous = (
            build_sample_matrices(observations, design)
        )

        experiment = "PXD066995_" + cv

        peptide_rows, peptide_audit, contrasts = analyze_entities(
            peptide_matrix,
            sample_conditions,
            pair_rows,
            experiment,
            "peptide",
        )

        gene_rows, gene_audit, gene_contrasts = analyze_entities(
            gene_matrix,
            sample_conditions,
            pair_rows,
            experiment,
            "gene",
        )

        # Save per-CV output.
        write_tsv(
            out / "PXD066995_{}_peptide_tests.tsv".format(suffix),
            peptide_rows,
        )
        write_tsv(
            out / "PXD066995_{}_gene_tests.tsv".format(suffix),
            gene_rows,
        )
        write_tsv(
            out / "PXD066995_{}_pairing_audit.tsv".format(suffix),
            peptide_audit + gene_audit,
        )
        write_tsv(
            out / "PXD066995_{}_ambiguous_gene_mappings.tsv".format(suffix),
            ambiguous,
        )

        all_peptide_rows.extend(peptide_rows)
        all_gene_rows.extend(gene_rows)
        all_pairing_audits.extend(peptide_audit + gene_audit)

        # Summary: count confirmed pairs from one audit per contrast.
        confirmed = max(
            [row["explicitly_confirmed_pairs"] for row in peptide_audit]
            or [0]
        )

        nmd_summary[cv] = {
            "status": "processed",
            "conditions": sorted(set(sample_conditions.values())),
            "contrasts": contrasts,
            "peptide_rows": len(peptide_rows),
            "gene_rows": len(gene_rows),
            "confirmed_pairs": confirmed,
            "samples": len(sample_conditions),
        }

        print(
            "{}: samples={}, peptide rows={}, gene rows={}, confirmed pairs={}"
            .format(
                cv,
                len(sample_conditions),
                len(peptide_rows),
                len(gene_rows),
                confirmed,
            )
        )

    write_tsv(
        out / "PXD066995_all_peptide_tests.tsv",
        all_peptide_rows,
    )
    write_tsv(
        out / "PXD066995_all_gene_tests.tsv",
        all_gene_rows,
    )
    write_tsv(
        out / "PXD066995_pairing_audit_all.tsv",
        all_pairing_audits,
    )

    # 3. Fisher ORA.
    print("\nRunning pathway Fisher tests...")
    strict_ora, proxy_ora = run_fisher_ora(
        all_gene_rows, root, out, MODULES
    )
    print(
        "Strict ORA rows={}, proxy ORA rows={}".format(
            len(strict_ora), len(proxy_ora)
        )
    )

    # 4. GSEA-style ranked pathway analysis.
    print("\nRunning preranked GSEA-style analyses...")
    gsea_rows = run_gsea(
        all_gene_rows,
        out,
        MODULES,
        max(100, args.permutations),
    )
    print("GSEA-style rows={}".format(len(gsea_rows)))

    # 5. Cross-CV Spearman and concordance.
    print("\nComparing CV -50 and CV -65...")
    cv_replication = compare_cv_settings(
        all_peptide_rows,
        all_gene_rows,
        out,
    )

    # 6. ERAP1 Spearman, with robust filtering of missing values.
    print("\nRunning ERAP1 correlations...")
    erap_summary = analyze_erap1_spearman(root, out)
    print(
        "ERAP1 gene rows={}, correlation rows={}".format(
            erap_summary.get("gene_rows", 0),
            len(erap_summary.get("correlations", [])),
        )
    )

    # 7. Joint hypothesis and researcher brief.
    write_joint_hypotheses(out)
    write_brief(
        out,
        nmd_summary,
        cv_replication,
        erap_summary,
        strict_ora,
        proxy_ora,
        gsea_rows,
    )

    # 8. Summary and explicit paired-hypothesis status.
    any_confirmed_pairs = any(
        row.get("explicitly_confirmed_pairs", 0) > 0
        for row in all_pairing_audits
    )

    paired_tests_run = any(
        numeric(row.get("paired_detection_mcnemar_p")) is not None
        or numeric(row.get("paired_intensity_wilcoxon_p")) is not None
        for row in all_peptide_rows + all_gene_rows
    )

    summary = {
        "generated_utc": timestamp(),
        "repository": str(root),
        "project_scope": "original 34-accession phase-based project",
        "phase": "6 — mechanism integration",
        "mechanistic_modules": len(MODULES),
        "NMD": nmd_summary,
        "paired_design": {
            "pairing_override_file": str(pair_path),
            "any_confirmed_pairs": any_confirmed_pairs,
            "paired_tests_run": paired_tests_run,
            "interpretation": (
                "Paired tests use only user-confirmed pair IDs."
                if paired_tests_run else
                "No confirmed pairs or insufficient complete pairs; "
                "paired p-values remain blank."
            ),
        },
        "counts": {
            "NMD_peptide_test_rows": len(all_peptide_rows),
            "NMD_gene_test_rows": len(all_gene_rows),
            "strict_ORA_rows": len(strict_ora),
            "proxy_ORA_rows": len(proxy_ora),
            "GSEA_style_rows": len(gsea_rows),
            "CV_Spearman_rows": len(cv_replication),
            "ERAP1_correlation_rows": len(
                erap_summary.get("correlations", [])
            ),
        },
        "limitations": [
            "The source-proteome universe is not assumed from the HLA ligandome.",
            "Strict NMD ORA remains untested until a matched source-proteome universe is supplied.",
            "Proxy ORA is hypothesis-generating only.",
            "GSEA-style ranking uses observed ligand-source genes, not whole-transcriptome expression.",
            "Paired tests require manually confirmed pair IDs.",
            "CV -50 and CV -65 are not independent publication-level replications.",
            "ERAP1 companion-proteome correlations are unpaired and exploratory.",
            "Separate studies cannot estimate a joint NMD x ERAP1 interaction.",
            "NMD mechanism requires transcript/splicing/PTC evidence.",
            "HLA restriction and T-cell recognition require independent validation.",
        ],
    }

    write_text(
        out / "STAGE10_V2_RUN_SUMMARY.json",
        json.dumps(summary, indent=2) + "\n",
    )

    print("\nSTAGE 10 v2 COMPLETED")
    print("Output: {}".format(out))
    print("Research brief: {}".format(
        out / "STEP6_RESEARCHER_BRIEF_v2.md"
    ))
    print("Pairing audit: {}".format(
        out / "PXD066995_pairing_audit_all.tsv"
    ))
    print("Review the pair override file before interpreting paired tests.")

    return 0


if __name__ == "__main__":
    sys.exit(main())
