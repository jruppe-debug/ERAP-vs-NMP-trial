
#!/usr/bin/env python3
"""
AACR Stage 11 — Step 4 effect stratification and prioritization.

Uses Stage 7, Stage 9, and Stage 10 v2 outputs.

Four strata:
  G1: detection-driven
  G2: conditional-intensity-driven
  G3: source-protein-associated
  G4: presentation-specific candidate after source adjustment

G1/G2 may co-occur. G3/G4 require a verified matched source-protein
measurement. Unpaired companion-proteome values are retained as context,
but are never used to assign G3/G4 or the source-protein score.

Effect score (0-100):
  Detection magnitude              25
  Conditional intensity magnitude  25
  Statistical support              20
  Directional replication          20
  Matched source-protein residual  10

The score is a research-prioritization tool, not a p-value or a
validated clinical/biological score. Every row reports score coverage.

Run:
  python .\\jobs\\stage11_effect_stratification.py --repo .

Optional:
  python .\\jobs\\stage11_effect_stratification.py --repo . --top 1000
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import statistics
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path


# ---------------------------------------------------------------------
# CONFIGURATION
# ---------------------------------------------------------------------

OUT_REL = Path("reports") / "step4_stratification"

DETECTION_THRESHOLD = 0.50
INTENSITY_THRESHOLD_LOG2 = 0.50
SOURCE_RESIDUAL_THRESHOLD_LOG2 = 0.50

WEIGHTS = {
    "detection": 25.0,
    "conditional_intensity": 25.0,
    "statistical_support": 20.0,
    "directional_replication": 20.0,
    "matched_source_residual": 10.0,
}

MODULES = {
    "antigen_processing_presentation": {
        "ERAP1", "ERAP2", "TAP1", "TAP2", "TAPBP", "TAPBPR",
        "B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F",
        "PSMB8", "PSMB9", "PSMB10", "PSME1", "PSME2",
        "NLRC5", "CALR", "CANX", "PDIA3",
    },
    "interferon_inflammatory_signaling": {
        "IFNGR1", "IFNGR2", "IFNAR1", "IFNAR2", "IFNG",
        "JAK1", "JAK2", "STAT1", "STAT2", "IRF1", "IRF7",
        "IRF9", "CXCL9", "CXCL10", "CXCL11", "GBP1",
        "ISG15", "MX1", "OAS1", "OAS2", "IFIT1", "IFIT2",
        "IFIT3", "DDX58", "IFIH1", "SOCS1", "SOCS3",
    },
    "costimulation_T_cell_activation": {
        "CD80", "CD86", "CD28", "CD40", "CD40LG",
        "TNFRSF9", "TNFRSF4", "ICOS", "CD70", "CD3D",
        "CD3E", "CD3G", "CD4", "CD8A", "CD8B",
        "IL2", "IL2RA", "IL7R", "IL15", "TRAC", "LCK", "ZAP70",
    },
    "immune_suppression_evasion": {
        "CD274", "PDCD1LG2", "PDCD1", "CTLA4", "LAG3",
        "HAVCR2", "TIGIT", "FOXP3", "TGFB1", "TGFB2",
        "TGFBR1", "TGFBR2", "IDO1", "IDO2", "IL10",
        "ARG1", "ENTPD1", "NT5E", "ADORA2A", "VTCN1",
        "VSIR", "BTLA", "TOX",
    },
    "protein_modification_NMD_proteasome_autophagy": {
        "SUMO1", "SUMO2", "SUMO3", "SAE1", "UBA2", "UBE2I",
        "SENP1", "SENP2", "UPF1", "UPF2", "UPF3A", "UPF3B",
        "SMG1", "SMG5", "SMG6", "SMG7", "SMG8", "SMG9",
        "RBM8A", "MAGOH", "EIF4A3", "DHX34", "RNPS1",
        "PSMB5", "PSMB6", "PSMB7", "PSMB8", "PSMB9",
        "PSMB10", "PSME1", "PSME2", "BECN1", "ATG3",
        "ATG5", "ATG7", "ATG12", "ATG16L1", "ULK1",
        "MAP1LC3A", "MAP1LC3B", "GABARAP", "SQSTM1",
        "LAMP1", "LAMP2",
    },
    "tumor_stress_treatment_emergent_pathology": {
        "TP53", "ATM", "ATR", "CHEK1", "CHEK2", "BRCA1",
        "BRCA2", "RAD51", "GADD45A", "H2AFX", "CDKN1A",
        "CDKN2A", "RB1", "GLB1", "LMNB1", "HIF1A",
        "EPAS1", "VEGFA", "SLC2A1", "LDHA", "CA9",
        "XBP1", "ATF4", "DDIT3", "HSPA5", "EIF2AK3",
        "ERN1", "ATF6", "BAX", "BCL2", "BBC3",
        "CASP3", "CASP8", "CASP9", "JUN", "FOS",
        "HSPA1A", "HSPA1B", "HMOX1", "NQO1",
    },
}


# ---------------------------------------------------------------------
# BASIC HELPERS
# ---------------------------------------------------------------------

def timestamp():
    return datetime.now(timezone.utc).isoformat()


def norm(value):
    return re.sub(
        r"[^a-z0-9]+", "_", str(value or "").strip().lower()
    ).strip("_")


def clean(value):
    return str(value or "").strip()


def number(value):
    try:
        x = float(str(value).strip())
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def median(values):
    vals = [float(x) for x in values if x is not None]
    return statistics.median(vals) if vals else None


def fmt(value):
    if value is None:
        return ""
    if isinstance(value, float):
        return "{:.10g}".format(value)
    return str(value)


def yes(value):
    return clean(value).lower() in {
        "yes", "true", "1", "confirmed"
    }


def sequence_key(value):
    return re.sub(r"[^A-Z]", "", str(value or "").upper())


def split_genes(value):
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
        print("WARNING: {}: {}".format(path, exc), file=sys.stderr)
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


def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def find_col(fields, aliases):
    lookup = {norm(field): field for field in fields}
    for alias in aliases:
        if norm(alias) in lookup:
            return lookup[norm(alias)]
    return ""


def get(row, column):
    return row.get(column, "") if column else ""


def first_number(row, aliases):
    for alias in aliases:
        value = number(row.get(alias))
        if value is not None:
            return value
    normalized = {norm(k): k for k in row}
    for alias in aliases:
        key = normalized.get(norm(alias))
        if key:
            value = number(row.get(key))
            if value is not None:
                return value
    return None


def module_membership(gene):
    gene = clean(gene).upper()
    return ";".join(
        module for module, genes in MODULES.items()
        if gene in genes
    )


def log10_q_support(qvalue):
    """
    Convert adjusted q to a bounded prioritization component.
    q >= .05 earns zero. q <= .00005 reaches full 20 points.
    This is NOT a significance transformation or inferential statistic.
    """
    if qvalue is None or qvalue <= 0 or qvalue > 0.05:
        return 0.0
    raw = math.log10(0.05 / qvalue) / 3.0
    return WEIGHTS["statistical_support"] * min(1.0, max(0.0, raw))


# ---------------------------------------------------------------------
# INPUT AUDIT AND SOURCE ANNOTATION
# ---------------------------------------------------------------------

def audit_file(path, label):
    rows, fields = read_tsv(path)
    return {
        "input": label,
        "path": str(path),
        "exists": "yes" if path.exists() else "no",
        "row_count": len(rows),
        "column_count": len(fields),
        "columns": ";".join(fields),
    }


def load_nmd_source_annotations(root):
    result = defaultdict(set)
    peptide_path = (
        root / "reports" / "stage9" /
        "PXD066995_minus50_sample_peptide_observations.tsv"
    )

    rows, fields = read_tsv(peptide_path)

    if not rows:
        return result

    seq_col = find_col(fields, ["peptide_sequence"])
    gene_col = find_col(fields, ["source_gene"])

    for row in rows:
        peptide = sequence_key(get(row, seq_col))
        for gene in split_genes(get(row, gene_col)):
            if peptide:
                result[peptide].add(gene)

    # Add CV -65 annotations too.
    peptide_path = (
        root / "reports" / "stage9" /
        "PXD066995_minus65_sample_peptide_observations.tsv"
    )
    rows, fields = read_tsv(peptide_path)
    seq_col = find_col(fields, ["peptide_sequence"])
    gene_col = find_col(fields, ["source_gene"])

    for row in rows:
        peptide = sequence_key(get(row, seq_col))
        for gene in split_genes(get(row, gene_col)):
            if peptide:
                result[peptide].add(gene)

    return result


def load_existing_source_bridge(root):
    path = (
        root / "reports" / "stage7" /
        "ERAP1_peptide_source_proteome_link.tsv"
    )
    rows, fields = read_tsv(path)

    accession_col = find_col(fields, ["accession"])
    contrast_col = find_col(fields, ["contrast"])
    peptide_col = find_col(fields, ["peptide_sequence", "sequence"])
    gene_col = find_col(fields, ["source_gene", "gene", "genes"])
    protein_col = find_col(
        fields, ["source_protein", "protein", "protein_group"]
    )
    protein_effect_col = find_col(
        fields,
        [
            "proteome_log2fc_inhibitor_vs_wt",
            "source_proteome_log2fc",
            "source_protein_log2fc",
        ],
    )
    adjusted_col = find_col(
        fields, ["source_adjusted_log2fc_exploratory"]
    )
    status_col = find_col(
        fields, ["source_adjustment_status"]
    )

    index = {}

    for row in rows:
        key = (
            clean(get(row, accession_col)).upper(),
            clean(get(row, contrast_col)),
            sequence_key(get(row, peptide_col)),
        )
        if not all(key):
            continue

        index[key] = {
            "genes": split_genes(get(row, gene_col)),
            "proteins": clean(get(row, protein_col)),
            "source_protein_effect_exploratory": number(
                get(row, protein_effect_col)
            ),
            "source_adjusted_effect_exploratory": number(
                get(row, adjusted_col)
            ),
            "source_adjustment_status": clean(
                get(row, status_col)
            ),
        }

    return index


def load_ko_source_annotations(root):
    path = (
        root / "reports" / "stage9" /
        "ERAP1_KO_sequence_annotation_bridge.tsv"
    )
    rows, fields = read_tsv(path)

    accession_col = find_col(fields, ["accession"])
    contrast_col = find_col(fields, ["contrast"])
    peptide_col = find_col(fields, ["peptide_sequence"])
    gene_col = find_col(fields, ["source_gene_annotation"])
    protein_col = find_col(fields, ["source_protein_annotation"])

    index = {}

    for row in rows:
        key = (
            clean(get(row, accession_col)).upper(),
            clean(get(row, contrast_col)),
            sequence_key(get(row, peptide_col)),
        )
        index[key] = {
            "genes": split_genes(get(row, gene_col)),
            "proteins": clean(get(row, protein_col)),
        }

    return index


def load_matched_source_effects(root):
    """
    Optional user-curated matched source-protein table.

    Required columns:
      experiment
      contrast
      source_gene
      source_protein_log2fc
      matched_design_confirmed
      mapping_source

    Only explicitly confirmed records are eligible for G3/G4.
    """
    path = (
        root / "data" / "reference" /
        "matched_source_protein_effects.tsv"
    )
    rows, fields = read_tsv(path)

    index = {}

    if not rows:
        return index, path

    exp_col = find_col(fields, ["experiment"])
    contrast_col = find_col(fields, ["contrast"])
    gene_col = find_col(fields, ["source_gene", "gene"])
    effect_col = find_col(fields, ["source_protein_log2fc"])
    confirmed_col = find_col(fields, ["matched_design_confirmed"])
    source_col = find_col(fields, ["mapping_source"])

    for row in rows:
        if not yes(get(row, confirmed_col)):
            continue

        key = (
            clean(get(row, exp_col)),
            clean(get(row, contrast_col)),
            clean(get(row, gene_col)).upper(),
        )
        effect = number(get(row, effect_col))

        if all(key) and effect is not None:
            index[key] = {
                "effect": effect,
                "mapping_source": clean(get(row, source_col)),
            }

    return index, path


def create_source_effect_template(root, out, records):
    """
    Create a blank, non-destructive template. It never treats the Stage 7
    unpaired proteome effect as a confirmed matched measurement.
    """
    path = (
        root / "data" / "reference" /
        "matched_source_protein_effects_TEMPLATE.tsv"
    )

    if path.exists():
        return path

    rows = []
    seen = set()

    for record in records:
        gene = clean(record.get("source_gene")).upper()
        if not gene:
            continue

        key = (
            record["experiment"],
            record["contrast"],
            gene,
        )
        if key in seen:
            continue
        seen.add(key)

        rows.append({
            "experiment": key[0],
            "contrast": key[1],
            "source_gene": gene,
            "source_protein_log2fc": "",
            "matched_design_confirmed": "no",
            "mapping_source": "",
            "notes": (
                "Populate only with measured source-protein effects from "
                "a compatible, confirmed matched experiment/contrast."
            ),
        })

    write_tsv(
        path,
        rows,
        [
            "experiment", "contrast", "source_gene",
            "source_protein_log2fc", "matched_design_confirmed",
            "mapping_source", "notes",
        ],
    )
    return path


# ---------------------------------------------------------------------
# READ STAGE 10 V2 NMD EFFECTS
# ---------------------------------------------------------------------

def load_nmd_records(root):
    source_annotations = load_nmd_source_annotations(root)
    raw = []

    for suffix, cv in [
        ("minus50", "CV_-50"),
        ("minus65", "CV_-65"),
    ]:
        for level in ["peptide", "gene"]:
            path = (
                root / "reports" / "stage10_v2" /
                "PXD066995_{}_{}_tests.tsv".format(suffix, level)
            )
            rows, fields = read_tsv(path)

            if not rows:
                continue

            for row in rows:
                entity = clean(row.get("entity"))
                if not entity:
                    continue

                if level == "gene":
                    genes = [entity.upper()]
                else:
                    genes = sorted(
                        source_annotations.get(sequence_key(entity), set())
                    )

                source_gene = genes[0] if len(genes) == 1 else ""
                experiment = "PXD066995_" + cv

                detection_delta = first_number(
                    row,
                    ["detection_prevalence_delta_B_minus_A"],
                )
                intensity_delta = first_number(
                    row,
                    ["conditional_intensity_delta_log2_B_minus_A"],
                )

                qvalues = [
                    first_number(row, ["unpaired_detection_fisher_q"]),
                    first_number(row, ["unpaired_intensity_mannwhitney_q"]),
                    first_number(row, ["paired_detection_mcnemar_q"]),
                    first_number(row, ["paired_intensity_wilcoxon_q"]),
                ]
                available_q = [q for q in qvalues if q is not None]
                best_q = min(available_q) if available_q else None

                raw.append({
                    "experiment": experiment,
                    "accession": "PXD066995",
                    "cv": cv,
                    "contrast": clean(row.get("contrast")),
                    "effect_level": level,
                    "entity": entity,
                    "source_gene": source_gene,
                    "source_gene_assignment": (
                        "single_gene" if source_gene
                        else "ambiguous_or_missing"
                    ),
                    "detection_delta": detection_delta,
                    "detection_basis": "sample_level_prevalence",
                    "detection_status": "",
                    "intensity_delta": intensity_delta,
                    "best_adjusted_q": best_q,
                    "source_protein_effect": None,
                    "source_effect_valid": False,
                    "source_effect_status": (
                        "no matched source-proteome effect supplied"
                    ),
                    "source_protein_effect_exploratory": None,
                    "source_adjusted_effect_exploratory": None,
                    "source_adjustment_status": "",
                    "input_file": str(path),
                })

    return raw


# ---------------------------------------------------------------------
# READ STAGE 7 ERAP1 EFFECTS
# ---------------------------------------------------------------------

def load_erap1_records(root):
    diff_path = (
        root / "reports" / "stage7" /
        "ERAP1_all_accession_differential_elution.tsv"
    )
    rows, fields = read_tsv(diff_path)

    if not rows:
        return []

    c_acc = find_col(fields, ["accession"])
    c_contrast = find_col(fields, ["contrast"])
    c_peptide = find_col(fields, ["peptide_sequence", "sequence"])
    c_status = find_col(fields, ["status", "detection_status"])
    c_intensity = find_col(
        fields,
        [
            "median_centered_log2fc",
            "conditional_intensity_log2fc",
            "peptide_log2fc",
            "intensity_log2fc",
            "log2fc",
        ],
    )
    c_q = find_col(
        fields,
        ["bh_q_value", "q_value", "adjusted_p_value", "qvalue", "q"],
    )

    bridge = load_existing_source_bridge(root)
    ko_annotations = load_ko_source_annotations(root)

    output = []

    for row in rows:
        accession = clean(get(row, c_acc)).upper()
        contrast = clean(get(row, c_contrast))
        peptide = clean(get(row, c_peptide))
        seq = sequence_key(peptide)
        if not accession or not contrast or not seq:
            continue

        status = clean(get(row, c_status)).lower()
        intensity = number(get(row, c_intensity))
        qvalue = number(get(row, c_q))

        # The original Stage 7 detection status is categorical.
        # It is NOT converted into an actual prevalence difference.
        if status == "gained":
            detection_delta = 1.0
        elif status == "lost":
            detection_delta = -1.0
        else:
            detection_delta = 0.0 if status in {
                "retained", "not_changed", "unchanged"
            } else None

        key = (accession, contrast, seq)
        annotation = bridge.get(key, {})
        ko_annotation = ko_annotations.get(key, {})

        genes = annotation.get("genes", [])
        if not genes:
            genes = ko_annotation.get("genes", [])

        source_effect_exploratory = annotation.get(
            "source_protein_effect_exploratory"
        )
        adjusted_exploratory = annotation.get(
            "source_adjusted_effect_exploratory"
        )

        output.append({
            "experiment": accession,
            "accession": accession,
            "cv": "",
            "contrast": contrast,
            "effect_level": "peptide",
            "entity": peptide,
            "source_gene": genes[0] if len(genes) == 1 else "",
            "source_gene_assignment": (
                "single_gene" if len(genes) == 1
                else "ambiguous_or_missing"
            ),
            "detection_delta": detection_delta,
            "detection_basis": "Stage7_categorical_status_not_prevalence",
            "detection_status": status,
            "intensity_delta": intensity,
            "best_adjusted_q": qvalue,
            "source_protein_effect": None,
            "source_effect_valid": False,
            "source_effect_status": (
                "Stage7 source bridge is condition-level/unpaired; "
                "not eligible for G3/G4 or source score"
            ),
            "source_protein_effect_exploratory": source_effect_exploratory,
            "source_adjusted_effect_exploratory": adjusted_exploratory,
            "source_adjustment_status": annotation.get(
                "source_adjustment_status", ""
            ),
            "input_file": str(diff_path),
        })

    return output


# ---------------------------------------------------------------------
# LOAD CONFIRMED MATCHED SOURCE EFFECTS
# ---------------------------------------------------------------------

def attach_matched_source_effects(records, root):
    matched, matched_path = load_matched_source_effects(root)

    for record in records:
        gene = clean(record.get("source_gene")).upper()
        key = (
            clean(record.get("experiment")),
            clean(record.get("contrast")),
            gene,
        )

        match = matched.get(key) if gene else None

        if match:
            record["source_protein_effect"] = match["effect"]
            record["source_effect_valid"] = True
            record["source_effect_status"] = (
                "confirmed_matched_source_proteome:" +
                match.get("mapping_source", "")
            )
        else:
            record["source_protein_effect"] = None
            record["source_effect_valid"] = False

    return matched_path


# ---------------------------------------------------------------------
# FOUR-GROUP STRATIFICATION AND EFFECT SCORE
# ---------------------------------------------------------------------

def direction(value):
    if value is None or value == 0:
        return 0
    return 1 if value > 0 else -1


def replication_lookup(records):
    """
    NMD: same peptide/gene and contrast across CV -50 vs CV -65.
    ERAP1: same peptide and contrast across PXD054491 vs PXD054494.
    """
    index = {}

    for row in records:
        key = (
            row["effect_level"],
            row["contrast"],
            row["entity"],
            row["experiment"],
        )
        index[key] = row

    results = {}

    for row in records:
        experiment = row["experiment"]

        if experiment == "PXD066995_CV_-50":
            counterpart = "PXD066995_CV_-65"
        elif experiment == "PXD066995_CV_-65":
            counterpart = "PXD066995_CV_-50"
        elif experiment == "PXD054491":
            counterpart = "PXD054494"
        elif experiment == "PXD054494":
            counterpart = "PXD054491"
        else:
            counterpart = ""

        key = (
            row["effect_level"],
            row["contrast"],
            row["entity"],
            counterpart,
        )
        other = index.get(key)

        if not other:
            results[id(row)] = {
                "state": "not_assessable_no_counterpart",
                "score": None,
                "comparison": counterpart,
            }
            continue

        a = row.get("intensity_delta")
        b = other.get("intensity_delta")

        metric = "conditional_intensity"

        if a is None or b is None:
            a = row.get("detection_delta")
            b = other.get("detection_delta")
            metric = "detection"

        da = direction(a)
        db = direction(b)

        if da == 0 or db == 0:
            state = "neutral_or_zero_effect"
            score = 10.0
        elif da == db:
            state = "directionally_concordant"
            score = 20.0
        else:
            state = "directionally_discordant"
            score = 0.0

        results[id(row)] = {
            "state": state,
            "score": score,
            "comparison": counterpart,
            "metric": metric,
            "counterpart_effect": b,
        }

    return results


def stratify_and_score(records):
    replication = replication_lookup(records)
    output = []

    for row in records:
        detection = number(row.get("detection_delta"))
        intensity = number(row.get("intensity_delta"))
        qvalue = number(row.get("best_adjusted_q"))

        detection_active = (
            detection is not None
            and abs(detection) >= DETECTION_THRESHOLD
        )
        intensity_active = (
            intensity is not None
            and abs(intensity) >= INTENSITY_THRESHOLD_LOG2
        )

        matched_source = (
            bool(row.get("source_effect_valid"))
            and number(row.get("source_protein_effect")) is not None
            and intensity is not None
        )

        residual = None
        group3 = "not_assessable"
        group4 = "not_assessable"

        if matched_source:
            residual = (
                intensity - float(row["source_protein_effect"])
            )

            same_direction = (
                direction(intensity) == direction(
                    float(row["source_protein_effect"])
                )
                and direction(intensity) != 0
            )

            if (
                same_direction
                and abs(residual) < SOURCE_RESIDUAL_THRESHOLD_LOG2
            ):
                group3 = "yes"
                group4 = "no"
            else:
                group3 = "no"
                group4 = "yes"

        group1 = "yes" if detection_active else "no"
        group2 = "yes" if intensity_active else "no"

        if matched_source and group4 == "yes":
            primary = "G4_presentation_specific_candidate"
        elif matched_source and group3 == "yes":
            primary = "G3_source_protein_associated"
        elif detection_active and intensity_active:
            primary = "G1_plus_G2_mixed_detection_and_intensity"
        elif detection_active:
            primary = "G1_detection_driven"
        elif intensity_active:
            primary = "G2_conditional_intensity_driven"
        else:
            primary = "no_large_effect_under_prespecified_thresholds"

        # Score component 1: detection magnitude.
        available_weight = 0.0
        score = 0.0
        detection_score = None

        if detection is not None:
            detection_score = (
                WEIGHTS["detection"] * min(1.0, abs(detection))
            )
            available_weight += WEIGHTS["detection"]
            score += detection_score

        # Score component 2: conditional intensity magnitude.
        intensity_score = None

        if intensity is not None:
            intensity_score = (
                WEIGHTS["conditional_intensity"]
                * min(1.0, abs(intensity) / 2.0)
            )
            available_weight += WEIGHTS["conditional_intensity"]
            score += intensity_score

        # Score component 3: statistical support.
        stat_score = None

        if qvalue is not None:
            stat_score = log10_q_support(qvalue)
            available_weight += WEIGHTS["statistical_support"]
            score += stat_score

        # Score component 4: directional replication.
        rep = replication.get(id(row), {})
        replication_score = rep.get("score")

        if replication_score is not None:
            available_weight += WEIGHTS["directional_replication"]
            score += replication_score

        # Score component 5: only matched source effects are eligible.
        source_score = None

        if matched_source and residual is not None:
            source_score = (
                WEIGHTS["matched_source_residual"]
                * min(1.0, abs(residual) / 2.0)
            )
            available_weight += WEIGHTS["matched_source_residual"]
            score += source_score

        completeness = available_weight
        scaled_score = (
            100.0 * score / available_weight
            if available_weight > 0 else None
        )

        # Source annotations are not source abundance.
        annotation_only = (
            row.get("source_gene_assignment") == "single_gene"
            and not matched_source
        )

        item = dict(row)
        item.update({
            "G1_detection_driven": group1,
            "G2_conditional_intensity_driven": group2,
            "G3_source_protein_associated": group3,
            "G4_presentation_specific_candidate": group4,
            "primary_effect_stratum": primary,
            "detection_threshold": DETECTION_THRESHOLD,
            "intensity_threshold_log2": INTENSITY_THRESHOLD_LOG2,
            "source_residual_log2": residual,
            "source_effect_matched_and_confirmed": (
                "yes" if matched_source else "no"
            ),
            "source_gene_annotation_only": (
                "yes" if annotation_only else "no"
            ),
            "replication_state": rep.get("state", ""),
            "replication_comparison": rep.get("comparison", ""),
            "replication_metric": rep.get("metric", ""),
            "replication_effect_in_counterpart": rep.get(
                "counterpart_effect"
            ),
            "score_detection_component": detection_score,
            "score_intensity_component": intensity_score,
            "score_statistical_component": stat_score,
            "score_replication_component": replication_score,
            "score_source_residual_component": source_score,
            "effect_score_raw": score,
            "effect_score_available_weight": available_weight,
            "effect_score_completeness_pct": completeness,
            "effect_score_scaled_available_components": scaled_score,
            "effect_score_interpretation": (
                "Prioritization score, not a p-value. Compare candidates "
                "with similar evidence completeness."
            ),
            "module_membership": module_membership(
                row.get("source_gene", "")
            ),
            "score_rankability": (
                "rankable_with_component_coverage"
                if available_weight >= 60
                else "low_component_coverage_review_before_ranking"
            ),
        })
        output.append(item)

    output.sort(
        key=lambda x: (
            x.get("effect_score_scaled_available_components")
            if x.get("effect_score_scaled_available_components") is not None
            else -1
        ),
        reverse=True,
    )

    for index, row in enumerate(output, start=1):
        row["effect_score_rank"] = (
            index
            if row.get("effect_score_scaled_available_components") is not None
            else ""
        )

    return output


# ---------------------------------------------------------------------
# JOINT NMD–ERAP1 SOURCE-GENE OVERLAY
# ---------------------------------------------------------------------

def joint_source_gene_overlay(root, out, stratified):
    nmd_genes = defaultdict(set)
    erap_genes = defaultdict(set)

    # NMD source genes from Stage 9 sample-resolved peptide observations.
    for suffix, cv in [
        ("minus50", "CV_-50"),
        ("minus65", "CV_-65"),
    ]:
        path = (
            root / "reports" / "stage9" /
            "PXD066995_{}_sample_peptide_observations.tsv".format(suffix)
        )
        rows, fields = read_tsv(path)
        seq_col = find_col(fields, ["peptide_sequence"])
        gene_col = find_col(fields, ["source_gene"])

        for row in rows:
            peptide = sequence_key(get(row, seq_col))
            for gene in split_genes(get(row, gene_col)):
                nmd_genes[gene].add(
                    "PXD066995_" + cv + ":" + peptide
                )

    # ERAP source genes from Stage 7 bridge.
    bridge = (
        root / "reports" / "stage7" /
        "ERAP1_peptide_source_proteome_link.tsv"
    )
    rows, fields = read_tsv(bridge)
    gene_col = find_col(fields, ["source_gene", "gene", "genes"])
    peptide_col = find_col(fields, ["peptide_sequence", "sequence"])
    accession_col = find_col(fields, ["accession"])

    for row in rows:
        peptide = sequence_key(get(row, peptide_col))
        accession = clean(get(row, accession_col)).upper()
        for gene in split_genes(get(row, gene_col)):
            erap_genes[gene].add(accession + ":" + peptide)

    # Add KO source annotations transferred by Stage 9.
    ko_path = (
        root / "reports" / "stage9" /
        "ERAP1_KO_sequence_annotation_bridge.tsv"
    )
    rows, fields = read_tsv(ko_path)
    gene_col = find_col(fields, ["source_gene_annotation"])
    peptide_col = find_col(fields, ["peptide_sequence"])
    accession_col = find_col(fields, ["accession"])

    for row in rows:
        peptide = sequence_key(get(row, peptide_col))
        accession = clean(get(row, accession_col)).upper()
        for gene in split_genes(get(row, gene_col)):
            erap_genes[gene].add(accession + ":" + peptide)

    shared = sorted(set(nmd_genes) & set(erap_genes))
    output = []

    for gene in shared:
        output.append({
            "source_gene": gene,
            "NMD_peptide_observation_count": len(nmd_genes[gene]),
            "ERAP1_peptide_annotation_count": len(erap_genes[gene]),
            "NMD_observations": ";".join(sorted(nmd_genes[gene])),
            "ERAP1_observations": ";".join(sorted(erap_genes[gene])),
            "mechanistic_module": module_membership(gene),
            "interpretation": (
                "Shared source-gene hypothesis across separate datasets. "
                "Not evidence that NMD and ERAP1 were perturbed together."
            ),
            "next_validation": (
                "Verify transcript source, protein abundance, peptide identity, "
                "HLA restriction, and within-model perturbation response."
            ),
        })

    write_tsv(
        out / "joint_NMD_ERAP1_shared_source_genes.tsv",
        output,
    )

    # Candidate table: strongest scored records whose source genes are shared.
    shared_set = set(shared)
    candidate_rows = [
        row for row in stratified
        if clean(row.get("source_gene")).upper() in shared_set
    ]
    write_tsv(
        out / "joint_NMD_ERAP1_shared_gene_effect_candidates.tsv",
        candidate_rows,
    )

    return output


# ---------------------------------------------------------------------
# SUMMARY TABLES AND DOCUMENTATION
# ---------------------------------------------------------------------

def make_group_summary(rows):
    groups = defaultdict(list)

    for row in rows:
        key = (
            row.get("experiment", ""),
            row.get("effect_level", ""),
            row.get("primary_effect_stratum", ""),
        )
        groups[key].append(row)

    output = []

    for (experiment, level, stratum), members in sorted(groups.items()):
        scores = [
            number(row.get("effect_score_scaled_available_components"))
            for row in members
        ]
        scores = [x for x in scores if x is not None]

        output.append({
            "experiment": experiment,
            "effect_level": level,
            "primary_effect_stratum": stratum,
            "record_count": len(members),
            "median_available_component_score": median(scores),
            "source_protein_matched_records": sum(
                1 for row in members
                if row.get("source_effect_matched_and_confirmed") == "yes"
            ),
            "records_with_q_value": sum(
                1 for row in members
                if number(row.get("best_adjusted_q")) is not None
            ),
        })

    return output


def make_module_summary(rows):
    grouped = defaultdict(list)

    for row in rows:
        modules = [
            x for x in clean(row.get("module_membership")).split(";")
            if x
        ]
        for module in modules:
            grouped[
                (row.get("experiment", ""), module)
            ].append(row)

    output = []

    for (experiment, module), members in sorted(grouped.items()):
        output.append({
            "experiment": experiment,
            "module": module,
            "record_count": len(members),
            "G1_detection_records": sum(
                1 for row in members
                if row.get("G1_detection_driven") == "yes"
            ),
            "G2_intensity_records": sum(
                1 for row in members
                if row.get("G2_conditional_intensity_driven") == "yes"
            ),
            "G3_source_associated_records": sum(
                1 for row in members
                if row.get("G3_source_protein_associated") == "yes"
            ),
            "G4_presentation_specific_records": sum(
                1 for row in members
                if row.get("G4_presentation_specific_candidate") == "yes"
            ),
            "median_effect_score": median([
                number(row.get("effect_score_scaled_available_components"))
                for row in members
            ]),
        })

    return output


def write_methodology(out):
    rows = [
        {
            "component": "Detection magnitude",
            "weight": 25,
            "calculation": "25 x min(abs(detection prevalence delta), 1)",
            "availability_rule": "A numeric sample-level detection delta or a categorical Stage 7 gained/lost status",
        },
        {
            "component": "Conditional intensity magnitude",
            "weight": 25,
            "calculation": "25 x min(abs(log2 intensity effect) / 2, 1)",
            "availability_rule": "Conditional effect measured among detected samples",
        },
        {
            "component": "Statistical support",
            "weight": 20,
            "calculation": "Bounded score from adjusted q; q >= 0.05 earns zero",
            "availability_rule": "An available adjusted q-value",
        },
        {
            "component": "Directional replication",
            "weight": 20,
            "calculation": "20 concordant; 10 neutral/zero; 0 discordant",
            "availability_rule": "Same peptide/gene and contrast found in the comparison dataset",
        },
        {
            "component": "Matched source-protein residual",
            "weight": 10,
            "calculation": "10 x min(abs(peptide log2 effect - source-protein log2 effect) / 2, 1)",
            "availability_rule": "Explicitly confirmed compatible source-proteome effect; unpaired companion data excluded",
        },
    ]
    write_tsv(out / "effect_score_method.tsv", rows)


def write_readme(out, rows, groups, joint):
    experiments = sorted({row["experiment"] for row in rows})
    source_matched = sum(
        1 for row in rows
        if row.get("source_effect_matched_and_confirmed") == "yes"
    )
    paired_ready = sum(
        1 for row in rows
        if row.get("source_effect_matched_and_confirmed") == "yes"
    )

    lines = [
        "# Step 4 — effect stratification and prioritization",
        "",
        "Generated: {}".format(timestamp()),
        "",
        "## Purpose",
        "",
        "This stage ranks observed peptide changes while preserving four "
        "distinct mechanistic explanations. It is part of the original "
        "34-accession project, not a replacement for the phase-based plan.",
        "",
        "## Four effect groups",
        "",
        "1. **G1 detection-driven:** the fraction of biological samples with "
        "an observed peptide changes.",
        "2. **G2 conditional-intensity-driven:** peptide abundance changes "
        "among samples in which the peptide is detected.",
        "3. **G3 source-protein-associated:** peptide and matched source-protein "
        "abundance changes are compatible in direction and magnitude.",
        "4. **G4 presentation-specific candidate:** a peptide effect remains "
        "after a valid matched source-protein adjustment.",
        "",
        "G1 and G2 may co-occur. G3 and G4 require matched source-protein "
        "measurements. They are marked not assessable when only source-gene "
        "annotation or unpaired companion proteomics is available.",
        "",
        "## Effect score",
        "",
        "The 0-100 score prioritizes candidates; it is not a significance "
        "test or validated biological scale. It combines detection magnitude, "
        "conditional intensity magnitude, adjusted statistical support, "
        "directional replication, and matched source-protein residual evidence.",
        "",
        "Each row includes the available score weight and completeness. "
        "Do not compare scores with substantially different completeness "
        "without reviewing their component values.",
        "",
        "## Current source-protein limitations",
        "",
        "- PXD060572 is a whole-proteome companion dataset, but its treatment "
        "mapping was not verified in the previous run.",
        "- Stage 7 source-protein adjustments are condition-level and unpaired.",
        "- PXD066995 sample-resolved tables provide source-gene/protein "
        "annotations, not independent source-protein abundance measurements.",
        "- Consequently, current records may be stratified into G1/G2, but "
        "G3/G4 should remain not assessable until matched data are supplied.",
        "",
        "To enable G3/G4, populate "
        "`data/reference/matched_source_protein_effects.tsv` using the "
        "template created by this stage. Only use `matched_design_confirmed=yes` "
        "when the source-protein measurement belongs to a compatible, verified "
        "sample design and contrast.",
        "",
        "## Current inputs",
        "",
        "Experiments represented: {}.".format(", ".join(experiments)),
        "Total effect records: {}.".format(len(rows)),
        "Records with matched source-protein effects: {}.".format(source_matched),
        "Shared NMD–ERAP1 source genes: {}.".format(len(joint)),
        "",
        "## NMD–ERAP1 interpretation",
        "",
        "Shared source genes are hypothesis-generating candidates only. "
        "The NMD and ERAP1 datasets are separate studies. Their overlap "
        "does not demonstrate a joint perturbation effect or synergy. "
        "A same-model factorial experiment is required to test the "
        "NMD-by-ERAP1 interaction.",
        "",
        "## How to present this",
        "",
        "Show the four groups separately. Report effect size, adjusted q, "
        "replication status, source-protein evidence status, and score "
        "completeness together. Do not present the score alone.",
        "",
        "A candidate is stronger when its peptide identity, source gene, "
        "transcript origin, source-protein measurement, HLA evidence, and "
        "replication all agree.",
    ]

    write_text(out / "STEP4_EFFECT_STRATIFICATION_README.md", "\n".join(lines))


# ---------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Step 4 four-group peptide effect stratification"
    )
    parser.add_argument("--repo", default=".")
    parser.add_argument("--top", type=int, default=1000)
    args = parser.parse_args()

    root = Path(args.repo).resolve()
    if not root.exists():
        raise SystemExit("Repository not found: {}".format(root))

    out = root / OUT_REL
    out.mkdir(parents=True, exist_ok=True)

    print("\nAACR Step 4 — effect stratification")
    print("Repository: {}".format(root))
    print("Output: {}".format(out))

    # Verify and audit expected inputs.
    expected = [
        ("NMD CV -50 peptide", root / "reports/stage10_v2/PXD066995_minus50_peptide_tests.tsv"),
        ("NMD CV -65 peptide", root / "reports/stage10_v2/PXD066995_minus65_peptide_tests.tsv"),
        ("NMD CV -50 gene", root / "reports/stage10_v2/PXD066995_minus50_gene_tests.tsv"),
        ("NMD CV -65 gene", root / "reports/stage10_v2/PXD066995_minus65_gene_tests.tsv"),
        ("ERAP1 differential", root / "reports/stage7/ERAP1_all_accession_differential_elution.tsv"),
        ("ERAP1 source bridge", root / "reports/stage7/ERAP1_peptide_source_proteome_link.tsv"),
        ("PXD060572 sample map", root / "reports/stage9/PXD060572_sample_map.tsv"),
    ]
    audit = [
        audit_file(path, label)
        for label, path in expected
    ]
    write_tsv(out / "STEP4_INPUT_AUDIT.tsv", audit)

    # Read NMD and ERAP1 effect records.
    print("\n[1/5] Loading NMD peptide/gene results...")
    nmd_records = load_nmd_records(root)
    print("NMD records: {}".format(len(nmd_records)))

    print("\n[2/5] Loading ERAP1 differential records...")
    erap_records = load_erap1_records(root)
    print("ERAP1 records: {}".format(len(erap_records)))

    records = nmd_records + erap_records

    if not records:
        raise SystemExit(
            "No input effect records found. Review STEP4_INPUT_AUDIT.tsv."
        )

    # Add matched source-protein effects only from a verified user-supplied table.
    template_path = create_source_effect_template(root, out, records)
    matched_path = attach_matched_source_effects(records, root)

    print("Matched source-effect table: {}".format(matched_path))
    print("Source-effect template: {}".format(template_path))

    # Four-group classification and effect score.
    print("\n[3/5] Stratifying records and calculating effect scores...")
    stratified = stratify_and_score(records)

    write_tsv(out / "effect_stratification_all.tsv", stratified)

    ranked = [
        row for row in stratified
        if row.get("effect_score_scaled_available_components") is not None
    ][:max(1, args.top)]
    write_tsv(out / "effect_score_ranked_candidates.tsv", ranked)

    # Group and mechanism summaries.
    group_summary = make_group_summary(stratified)
    module_summary = make_module_summary(stratified)

    write_tsv(out / "effect_group_summary.tsv", group_summary)
    write_tsv(out / "effect_module_summary.tsv", module_summary)
    write_methodology(out)

    # Interlocked NMD-ERAP1 source-gene overlay.
    print("\n[4/5] Building joint NMD-ERAP1 source-gene overlay...")
    joint = joint_source_gene_overlay(root, out, stratified)
    print("Shared source genes: {}".format(len(joint)))

    # Research-facing explanation.
    print("\n[5/5] Writing Step 4 summary...")
    write_readme(out, stratified, group_summary, joint)

    group_counts = defaultdict(int)
    for row in stratified:
        group_counts[row["primary_effect_stratum"]] += 1

    summary = {
        "generated_utc": timestamp(),
        "repository": str(root),
        "project_scope": "original 34-accession, phase-based project",
        "step": "4 — effect stratification and prioritization",
        "input_effect_records": len(records),
        "NMD_effect_records": len(nmd_records),
        "ERAP1_effect_records": len(erap_records),
        "primary_stratum_counts": dict(group_counts),
        "matched_source_protein_records": sum(
            1 for row in stratified
            if row.get("source_effect_matched_and_confirmed") == "yes"
        ),
        "shared_NMD_ERAP1_source_genes": len(joint),
        "score_weights": WEIGHTS,
        "thresholds": {
            "detection_prevalence_delta": DETECTION_THRESHOLD,
            "conditional_intensity_abs_log2": INTENSITY_THRESHOLD_LOG2,
            "source_residual_abs_log2": SOURCE_RESIDUAL_THRESHOLD_LOG2,
        },
        "limitations": [
            "The score is a prioritization device, not a validated biological score.",
            "Stage 7 source adjustments are unpaired and excluded from G3/G4.",
            "PXD066995 source annotations are not source-protein abundance.",
            "No paired sample tests are newly inferred by this stage.",
            "CV -50 and CV -65 are within-accession settings, not independent studies.",
            "Shared NMD-ERAP1 genes do not establish a joint perturbation interaction.",
            "A matched source-proteome table is needed to populate G3/G4.",
        ],
        "outputs": str(out),
    }

    write_text(
        out / "STEP4_RUN_SUMMARY.json",
        json.dumps(summary, indent=2) + "\n",
    )

    print("\nSTEP 4 COMPLETED")
    print("Effect records: {}".format(len(stratified)))
    print("Shared NMD-ERAP1 genes: {}".format(len(joint)))
    print("Outputs: {}".format(out))
    print("Start with: {}".format(
        out / "STEP4_EFFECT_STRATIFICATION_README.md"
    ))

    for group, count in sorted(group_counts.items()):
        print("  {}: {}".format(group, count))

    return 0


if __name__ == "__main__":
    sys.exit(main())
